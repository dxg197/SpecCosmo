#!/usr/bin/env python3
"""Generate runtime/src/specderiv_tables.h from SpecGRMHD/src/SpecDeriv_<Kind>.c.

The derivative engine (runtime/src/specderiv.c) can replace SpecDeriv_<Kind>_Derivative[2] and
SpecDeriv_Write_<Kind>. Which caller arrays are differentiated, and which derivative ends up in
which caller array, is read here from those two C functions: their per-point code is executed
symbolically for interior points, the low and high ghost corners and the other ghost points.
The script stops if the code has a form it does not understand, or if the result is anything
other than "transform result at interior points, zero at ghost points, inputs unchanged"
(which holds for every kind at present).

Usage: specderiv_tables.py [--check]   (--check: fail if the header is out of date)
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', '..', 'SpecGRMHD', 'src')
OUT = os.path.join(HERE, '..', 'runtime', 'src', 'specderiv_tables.h')

# kind: (file suffix, derivative routine, caller array name)
KINDS = [
    ('Scalar', 'SpecDeriv_Scalar_Derivative', 'scalar'),
    ('Scalar2', 'SpecDeriv_Scalar_Derivative2', 'scalar2'),
    ('Vector', 'SpecDeriv_Vector_Derivative', 'vector'),
    ('Vector2', 'SpecDeriv_Vector_Derivative2', 'vector2'),
    ('Tensor', 'SpecDeriv_Tensor_Derivative', 'tensor'),
    ('Tensor2', 'SpecDeriv_Tensor_Derivative2', 'tensor2'),
]
DNAMES = ['1', '2', '3', '11', '22', '33', '12', '13', '23']


def fail(msg):
    raise SystemExit('specderiv_tables.py: ' + msg)


def strip(s):
    """Blank out comments and string/char literals, keeping offsets and newlines."""
    out = list(s)
    i, n = 0, len(s)
    while i < n:
        if s.startswith('//', i):
            j = s.find('\n', i)
            j = n if j < 0 else j
        elif s.startswith('/*', i):
            j = s.find('*/', i + 2)
            j = n if j < 0 else j + 2
        elif s[i] in '"\'':
            q, j = s[i], i + 1
            while j < n and s[j] != q:
                j += 2 if s[j] == '\\' else 1
            j += 1
        else:
            i += 1
            continue
        for k in range(i, min(j, n)):
            if s[k] != '\n':
                out[k] = ' '
        i = j
    return ''.join(out)


def block_end(s, b):
    """index of the '}' matching the '{' at b"""
    d = 0
    for i in range(b, len(s)):
        d += (s[i] == '{') - (s[i] == '}')
        if d == 0:
            return i
    fail('unbalanced braces')


def function_body(s, name):
    m = re.search(r'\nvoid\s+' + name + r'\s*\([^;{]*\)\s*\{', s)
    if not m:
        fail('no function ' + name)
    b = m.end() - 1
    return s[b + 1:block_end(s, b)]


def point_loops(body):
    """[(region, point code)] for each k/j/i loop nest; region from the k start value."""
    out, pos = [], 0
    for m in re.finditer(r'for\s*\(\s*k\s*=\s*([^;]+);[^)]*\)', body):
        if m.start() < pos:
            continue
        jm = re.compile(r'for\s*\(\s*j\s*=[^)]*\)').search(body, m.end())
        im = re.compile(r'for\s*\(\s*i\s*=[^)]*\)').search(body, jm.end())
        b = body.find('{', im.end())
        e = block_end(body, b)
        region = {'0': 'all-or-low', 'kstart': 'interior', 'kend': 'high'}.get(m.group(1).strip())
        if region is None:
            fail('unexpected loop start ' + m.group(1))
        out.append((region, body[b + 1:e]))
        pos = e
    return out


def to_python(c):
    """Translate the restricted C of a point body: for(v=a; v<b; v++) {...} and
    x[..][index] = y[..][index] | 0.0 ;  into Python calling put()/get()/key()."""
    c = re.sub(r'index\s*=\s*CCTK_GFINDEX3D\([^;]*\)\s*;', '', c)
    toks = re.findall(r'\s*(for\s*\(\s*\w+\s*=\s*\d+\s*;\s*\w+\s*<\s*\d+\s*;\s*\w+\+\+\s*\)|\{|\}|[^;{}]+;)', c)
    if ''.join(re.sub(r'\s', '', t) for t in toks) != re.sub(r'\s', '', c):
        fail('cannot parse point code:\n' + c)
    lines, ind = [], 0
    for t in toks:
        t = t.strip()
        m = re.match(r'for\s*\(\s*(\w+)\s*=\s*(\d+)\s*;\s*\w+\s*<\s*(\d+)', t)
        if m:
            lines.append('  ' * ind + 'for %s in range(%s, %s):' % m.groups())
        elif t == '{':
            ind += 1
        elif t == '}':
            ind -= 1
        else:
            st = t.rstrip(';').strip()
            a = re.match(r'^(\w+)((?:\[[^\]]+\])*)\s*\[\s*index\s*\]\s*=\s*(.+)$', st)
            if not a:
                fail('cannot parse statement: ' + st)
            lhs = 'key(%r, [%s])' % (a.group(1), ', '.join(re.findall(r'\[([^\]]+)\]', a.group(2))))
            rhs = a.group(3).strip()
            r = re.match(r'^(\w+)((?:\[[^\]]+\])*)\s*\[\s*index\s*\]$', rhs)
            if rhs == '0.0':
                val = '0.0'
            elif r:
                val = 'get(key(%r, [%s]))' % (r.group(1), ', '.join(re.findall(r'\[([^\]]+)\]', r.group(2))))
            else:
                fail('cannot parse value: ' + rhs)
            lines.append('  ' * ind + 'put(%s, %s)' % (lhs, val))
    return '\n'.join(lines) or 'pass'


def analyse(kind, routine, arr):
    s = strip(open(os.path.join(SRC, 'SpecDeriv_%s.c' % kind)).read())
    D = point_loops(function_body(s, routine))
    W = point_loops(function_body(s, 'SpecDeriv_Write_' + kind))
    if [r for r, _ in D] != ['all-or-low'] or [r for r, _ in W] != ['all-or-low', 'high', 'interior']:
        fail('%s: unexpected loop structure' % kind)
    calls = re.findall(r'\b(SpecDeriv_\w+)\s*\(', function_body(s, routine))
    if calls != ['SpecDeriv_SpecGalMethod_' + kind, 'SpecDeriv_Write_' + kind]:
        fail('%s: unexpected calls %s' % (kind, calls))
    final = {}
    # the Derivative loop runs over every point; Write's first loop is the low corner (k, j and i
    # all below the ghost width), its second the high corner, its third the interior
    for region, extra in (('interior', W[2][1]), ('low', W[0][1]), ('high', W[1][1]), ('ghost', None)):
        mem = {}

        def key(n, idx):
            return n + ''.join('[%d]' % x for x in idx)

        def get(k):
            if k in mem:
                return mem[k]
            if k.startswith('temp_phi') and not k.startswith('temp_phi0'):
                return ('T', k[len('temp_phi'):])
            return ('in', k)

        env = {'key': key, 'get': get, 'put': lambda k, v: mem.__setitem__(k, v)}
        exec(to_python(D[0][1]), env)
        if extra is not None:
            exec(to_python(extra), env)
        final[region] = mem
    ins = {k[len('temp_phi0'):]: v for k, v in final['interior'].items() if k.startswith('temp_phi0')}
    outs = {k: v for k, v in final['interior'].items() if k.startswith(arr + '[')}
    for region in ('low', 'high', 'ghost'):
        got = {k: v for k, v in final[region].items() if k.startswith(arr + '[')}
        if set(got) != set(outs) or any(v != 0.0 for v in got.values()):
            fail('%s: outputs are not all zero at %s ghost points' % (kind, region))
    inpaths = set()
    for s_, v in ins.items():
        if not (isinstance(v, tuple) and v[0] == 'in'):
            fail('%s: input %s is %r' % (kind, s_, v))
        inpaths.add(v[1])
    if inpaths & set(outs):
        fail('%s: an input array is also written' % kind)
    return ins, outs


def generate():
    lines = ['/* Generated by tools/specderiv_tables.py from SpecGRMHD/src/SpecDeriv_<Kind>.c: do not edit.',
             ' * SpecDeriv_<Kind>_Derivative[2](GH, array): array[in.path] are the inputs; out.path gets',
             ' * derivative DNAME[out.d] of input out.in at interior points and 0 at ghost points. */']
    kinds = []
    for kind, routine, arr in KINDS:
        ins, outs = analyse(kind, routine, arr)
        order = sorted(ins, key=lambda s_: ins[s_][1])
        idx = lambda path: [int(x) for x in re.findall(r'\[(\d+)\]', path)]
        c = lambda p: '{' + ', '.join(str(x) for x in p + [0] * (4 - len(p))) + '}'
        depth = len(idx(ins[order[0]][1]))
        lines.append('static const sd_in_t SD_%s_IN[] = {%s};' % (
            kind, ', '.join('{%s, "%s"}' % (c(idx(ins[s_][1])), s_) for s_ in order)))
        lines.append('static const sd_out_t SD_%s_OUT[] = {' % kind)
        for path in sorted(outs, key=idx):
            v = outs[path]
            if not (isinstance(v, tuple) and v[0] == 'T'):
                fail('%s: output %s is %r' % (kind, path, v))
            m = re.match(r'^(11|22|33|12|13|23|1|2|3)(.*)$', v[1])
            if not m or m.group(2) not in ins:
                fail('%s: output %s comes from unknown temp_phi%s' % (kind, path, v[1]))
            lines.append('    {%s, %d, %d},' % (c(idx(path)), DNAMES.index(m.group(1)), order.index(m.group(2))))
        lines.append('};')
        kinds.append('    {"%s", %d, %d, SD_%s_IN, %d, SD_%s_OUT},' % (kind, depth, len(order), kind, len(outs), kind))
    lines.append('static const sd_kind_t SD_KINDS[] = {')
    lines += kinds
    lines.append('};')
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    text = generate()
    if '--check' in sys.argv:
        old = open(OUT).read() if os.path.exists(OUT) else ''
        if old != text:
            fail('runtime/src/specderiv_tables.h is out of date: run tools/specderiv_tables.py')
        print('specderiv_tables.h is up to date')
    else:
        open(OUT, 'w').write(text)
        print('wrote', os.path.normpath(OUT))
