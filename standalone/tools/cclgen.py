#!/usr/bin/env python3
"""
cclgen.py - generate Cactus-compatible bindings for the standalone SpecCosmo build.

Reads interface.ccl / param.ccl / schedule.ccl / src/make.code.defn of every thorn
(physics thorns under thorns/, infrastructure pseudo-thorns under runtime/ccl/)
and writes, under <outdir>:

  common/cctki_params.h      parameter structs (shared by C and the runtime)
  common/cctki_params.c      parameter storage + metadata table
  common/cctki_thorns.c      thorn table, group table, registration entry point
  common/cctki_groups.h      compile-time group ids
  <Thorn>/include/cctk_Arguments.h, cctk_Parameters.h, cctk_Functions.h
  <Thorn>/cctki_bindings_<Thorn>.c   schedule + Fortran wrappers
  <Thorn>/sources.txt        source list from make.code.defn
  params_schema.json         parameter metadata for the GUI

The physics source files are never modified.
"""
import json
import os
import re
import sys

# ----------------------------------------------------------------------------
# Lexing helpers
# ----------------------------------------------------------------------------

def strip_comments(text):
    """Remove # comments (not inside double/single quoted strings)."""
    out = []
    for line in text.splitlines():
        res, q = [], None
        for ch in line:
            if q:
                res.append(ch)
                if ch == q:
                    q = None
            elif ch in "\"'":
                q = ch
                res.append(ch)
            elif ch == "#":
                break
            else:
                res.append(ch)
        out.append("".join(res))
    return "\n".join(out)


def join_continuations(text):
    return re.sub(r"\\[ \t]*\n", " ", text)


def read(path):
    if not os.path.exists(path):
        return ""
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()

# ----------------------------------------------------------------------------
# interface.ccl
# ----------------------------------------------------------------------------

class Group:
    def __init__(self):
        self.thorn = None
        self.impl = None
        self.name = None
        self.access = "private"
        self.vtype = "REAL"
        self.gtype = "GF"
        self.timelevels = "1"
        self.vector = None        # expression string for vector groups
        self.vars = []
        self.dim = 3
        self.size = None          # list of size expressions for arrays
        self.distrib = "DEFAULT"
        self.tags = ""
        self.desc = ""
        self.gid = -1


def parse_interface(thorn, text):
    text = join_continuations(strip_comments(text))
    info = {"implements": None, "inherits": [], "friends": [], "groups": []}
    access = "private"
    pos = 0
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        i += 1
        if not line:
            continue
        m = re.match(r"(?i)implements\s*:\s*(\w+)", line)
        if m:
            info["implements"] = m.group(1)
            continue
        m = re.match(r"(?i)inherits\s*:\s*(.*)", line)
        if m:
            info["inherits"] += [x for x in re.split(r"[\s,]+", m.group(1)) if x]
            continue
        m = re.match(r"(?i)friend\s*:\s*(.*)", line)
        if m:
            info["friends"] += [x for x in re.split(r"[\s,]+", m.group(1)) if x]
            continue
        m = re.match(r"(?i)(public|protected|private)\s*:\s*$", line)
        if m:
            access = m.group(1).lower()
            continue
        if re.match(r"(?i)(uses|provides|requires|inherits)\b", line):
            continue
        if re.search(r"(?i)\bFUNCTION\b", line):
            # aliased function prototype, may span lines until parens balance
            depth = line.count("(") - line.count(")")
            while depth > 0 and i < len(lines):
                depth += lines[i].count("(") - lines[i].count(")")
                i += 1
            continue
        m = re.match(r"(?i)(?:CCTK_)?(REAL|INT|COMPLEX|BYTE|CHAR)\s+(\w+)(\s*\[([^\]]+)\])?(.*)$", line)
        if m:
            g = Group()
            g.thorn = thorn
            g.access = access
            g.vtype = m.group(1).upper()
            g.name = m.group(2)
            g.vector = m.group(4).strip() if m.group(4) else None
            rest = m.group(5)
            # The rest of the header may continue onto following lines until '{' or a
            # description string or a blank line.
            body = None
            while True:
                if "{" in rest:
                    pre, post = rest.split("{", 1)
                    rest = pre
                    body = post
                    break
                if i < len(lines) and lines[i].strip().startswith("{"):
                    body = lines[i].strip()[1:]
                    i += 1
                    break
                break
            attrs = rest
            if body is not None:
                while "}" not in body and i < len(lines):
                    body += "\n" + lines[i]
                    i += 1
                varpart, after = body.split("}", 1)
                g.vars = [v for v in re.split(r"[\s,]+", varpart) if v]
                dm = re.search(r'"([^"]*)"', after)
                if dm:
                    g.desc = dm.group(1)
            else:
                g.vars = [g.name]
                dm = re.search(r'"([^"]*)"\s*$', attrs)
                if dm:
                    g.desc = dm.group(1)
                    attrs = attrs[: dm.start()]
            # attributes
            def attr(name):
                mm = re.search(r"(?i)\b" + name + r"\s*=\s*('[^']*'|\"[^\"]*\"|[^\s]+)", attrs)
                if not mm:
                    return None
                v = mm.group(1)
                if len(v) >= 2 and v[0] == v[-1] and v[0] in "'\"":
                    v = v[1:-1]
                return v
            t = attr("TYPE")
            if t:
                g.gtype = t.upper()
            tl = attr("TIMELEVELS")
            if tl:
                g.timelevels = tl
            d = attr("DIM")
            if d:
                g.dim = int(d)
            s = attr("SIZE")
            if s:
                g.size = [x.strip() for x in s.split(",")]
            ds = attr("DISTRIB")
            if ds:
                g.distrib = ds.upper()
            tg = attr("TAGS")
            if tg:
                g.tags = tg
            if g.gtype == "SCALAR":
                g.dim = 0
            info["groups"].append(g)
            continue
        # unknown lines are ignored (USES INCLUDE etc.)
    return info

# ----------------------------------------------------------------------------
# param.ccl
# ----------------------------------------------------------------------------

class Param:
    def __init__(self):
        self.thorn = None
        self.impl = None
        self.name = None
        self.ptype = None    # REAL INT BOOLEAN KEYWORD STRING
        self.access = "private"
        self.desc = ""
        self.ranges = []     # list of (range, description)
        self.default = None
        self.steerable = "never"
        self.accumulator = None
        self.accumulator_base = None


TYPE_RE = r"(CCTK_REAL|CCTK_INT|REAL|INT|BOOLEAN|KEYWORD|STRING)"


def norm_type(t):
    t = t.upper().replace("CCTK_", "")
    return t


def parse_param(thorn, text):
    text = join_continuations(strip_comments(text))
    info = {"params": [], "uses": []}  # uses: (impl, type, name)
    access = "private"
    shares = None
    i = 0
    n = len(text)
    lines = text.split("\n")
    li = 0
    while li < len(lines):
        line = lines[li].strip()
        li += 1
        if not line:
            continue
        m = re.match(r"(?i)(global|restricted|private)\s*:\s*$", line)
        if m:
            access = m.group(1).lower()
            shares = None
            continue
        m = re.match(r"(?i)shares\s*:\s*(\w+)", line)
        if m:
            shares = m.group(1)
            continue
        m = re.match(r"(USES|EXTENDS)\s+" + TYPE_RE + r"\s+(\w+)", line, re.I)
        if m:
            info["uses"].append((shares, norm_type(m.group(2)), m.group(3)))
            # skip an optional range block
            if "{" in line or (li < len(lines) and lines[li].strip().startswith("{")):
                depth = line.count("{") - line.count("}")
                if depth == 0 and "{" not in line:
                    depth = 0
                while li < len(lines) and (depth > 0 or lines[li].strip().startswith("{")):
                    depth += lines[li].count("{") - lines[li].count("}")
                    li += 1
                    if depth <= 0:
                        break
            continue
        m = re.match(TYPE_RE + r"\s+(\w+)(\s*\[[^\]]*\])?\s*(.*)$", line, re.I)
        if m:
            p = Param()
            p.thorn = thorn
            p.ptype = norm_type(m.group(1))
            p.name = m.group(2)
            p.access = access
            rest = m.group(4)
            dm = re.match(r'\s*"((?:[^"\\]|\\.)*)"(.*)$', rest)
            if dm:
                p.desc = re.sub(r"\s+", " ", dm.group(1)).strip()
                rest = dm.group(2)
            am = re.search(r"(?i)STEERABLE\s*=\s*(\w+)", rest)
            if am:
                p.steerable = am.group(1).lower()
            am = re.search(r"(?i)ACCUMULATOR\s*=\s*\(([^)]*)\)", rest)
            if am:
                p.accumulator = am.group(1)
            am = re.search(r"(?i)ACCUMULATOR-BASE\s*=\s*([\w:]+)", rest)
            if am:
                p.accumulator_base = am.group(1)
            # gather range block
            block = ""
            after = ""
            if "{" in rest:
                block = rest.split("{", 1)[1]
            else:
                while li < len(lines) and not lines[li].strip():
                    li += 1
                if li < len(lines) and lines[li].strip().startswith("{"):
                    block = lines[li].strip()[1:]
                    li += 1
            def close_pos(b):
                q = None
                for k, ch in enumerate(b):
                    if q:
                        if ch == q:
                            q = None
                    elif ch == '"':
                        q = ch
                    elif ch == "}":
                        return k
                return -1
            while close_pos(block) < 0 and li < len(lines):
                block += "\n" + lines[li]
                li += 1
            k = close_pos(block)
            if k >= 0:
                rb, after = block[:k], block[k + 1:]
            else:
                rb, after = block, ""
            for rl in rb.split("\n"):
                rl = rl.strip()
                if not rl:
                    continue
                if "::" in rl:
                    r, d = rl.split("::", 1)
                    p.ranges.append((r.strip().strip('"'), d.strip().strip('"')))
                else:
                    p.ranges.append((rl.strip('"'), ""))
            after = after.strip()
            if not after and li < len(lines):
                # default may be on the next line
                nxt = lines[li].strip()
                if nxt and not re.match(TYPE_RE + r"\s", nxt, re.I) and not re.match(r"(?i)(global|restricted|private|shares|uses|extends)\b", nxt):
                    after = nxt
                    li += 1
            dv = after
            if dv.startswith('"'):
                mm = re.match(r'"((?:[^"\\]|\\.)*)"', dv)
                dv = mm.group(1) if mm else dv.strip('"')
                dv = re.sub(r"\s+", " ", dv).strip() if p.ptype == "STRING" and "\n" in dv else dv
            else:
                dv = dv.split()[0] if dv.split() else ""
            p.default = dv
            info["params"].append(p)
            continue
    return info

# ----------------------------------------------------------------------------
# schedule.ccl
# ----------------------------------------------------------------------------

TOKEN_RE = re.compile(r'"(?:[^"\\]|\\.)*"|\w+(?:::\w+)?(?:\[\d+\])?|[{}()\[\],:;!=<>&|+\-*/.]+|\S')


def parse_schedule(text):
    """Return a list of statements: ('storage', [names]) | ('sched', dict) | ('if', cond, then, else)."""
    text = join_continuations(strip_comments(text))
    toks = []
    # keep line info for block bodies
    pos = 0
    src = text

    def skip_ws(p):
        while p < len(src) and src[p].isspace():
            p += 1
        return p

    def read_balanced(p, open_ch, close_ch):
        assert src[p] == open_ch
        depth = 0
        start = p
        while p < len(src):
            c = src[p]
            if c == '"':
                p += 1
                while p < len(src) and src[p] != '"':
                    if src[p] == "\\":
                        p += 1
                    p += 1
            elif c == open_ch:
                depth += 1
            elif c == close_ch:
                depth -= 1
                if depth == 0:
                    return src[start + 1:p], p + 1
            p += 1
        raise SyntaxError("unbalanced " + open_ch)

    def parse_block(p, end):
        stmts = []
        while True:
            p = skip_ws(p)
            if p >= end:
                return stmts, p
            m = re.compile(r"(?i)STORAGE\s*:\s*([^\n]*)").match(src, p)
            if m:
                names = [x for x in re.split(r"[\s,]+", m.group(1).strip()) if x]
                stmts.append(("storage", names))
                p = m.end()
                continue
            m = re.compile(r"(?i)if\b\s*").match(src, p)
            if m:
                p = skip_ws(m.end())
                cond, p = read_balanced(p, "(", ")")
                p = skip_ws(p)
                body, p = read_balanced(p, "{", "}")
                then, _ = parse_sub(body)
                els = []
                q = skip_ws(p)
                m2 = re.compile(r"(?i)else\b").match(src, q)
                if m2:
                    q = skip_ws(m2.end())
                    m3 = re.compile(r"(?i)if\b").match(src, q)
                    if m3:
                        sub, p = parse_block_one_if(q)
                        els = sub
                    else:
                        body2, p = read_balanced(q, "{", "}")
                        els, _ = parse_sub(body2)
                stmts.append(("if", cond.strip(), then, els))
                continue
            m = re.compile(r"(?i)schedule\b").match(src, p)
            if m:
                p = m.end()
                # header until '{'
                hdr_end = src.index("{", p)
                hdr = src[p:hdr_end]
                body, p = read_balanced(hdr_end, "{", "}")
                p = skip_ws(p)
                desc = ""
                if p < len(src) and src[p] == '"':
                    mm = re.compile(r'"((?:[^"\\]|\\.)*)"').match(src, p)
                    desc = mm.group(1)
                    p = mm.end()
                stmts.append(("sched", parse_sched_header(hdr, body, desc)))
                continue
            # Unknown token: skip line
            nl = src.find("\n", p)
            p = end if nl < 0 else nl + 1

    def parse_block_one_if(q):
        # parse a single 'if' statement starting at q, return list with it
        nonlocal src
        stmts, p = [], q
        m = re.compile(r"(?i)if\b\s*").match(src, p)
        p = skip_ws(m.end())
        cond, p = read_balanced(p, "(", ")")
        p = skip_ws(p)
        body, p = read_balanced(p, "{", "}")
        then, _ = parse_sub(body)
        els = []
        q2 = skip_ws(p)
        m2 = re.compile(r"(?i)else\b").match(src, q2)
        if m2:
            q2 = skip_ws(m2.end())
            if re.compile(r"(?i)if\b").match(src, q2):
                els, p = parse_block_one_if(q2)
            else:
                body2, p = read_balanced(q2, "{", "}")
                els, _ = parse_sub(body2)
        return [("if", cond.strip(), then, els)], p

    def parse_sub(text_):
        nonlocal src
        saved = src
        src = text_
        try:
            r = parse_block(0, len(src))
        finally:
            src = saved
        return r

    stmts, _ = parse_block(0, len(src))
    return stmts


def parse_names(s):
    s = s.strip()
    if s.startswith("("):
        s = s[1:s.rindex(")")]
    return [x for x in re.split(r"[\s,]+", s) if x]


def parse_sched_header(hdr, body, desc):
    hdr = " ".join(hdr.split())
    d = {"group": False, "name": None, "as": None, "where": None, "at": True,
         "before": [], "after": [], "while": [], "if": [], "lang": None,
         "options": [], "storage": [], "sync": [], "desc": desc, "triggers": []}
    toks = re.findall(r"\([^)]*\)|[^\s()]+", hdr)
    i = 0
    if toks[i].upper() == "GROUP":
        d["group"] = True
        i += 1
    d["name"] = toks[i]
    i += 1
    while i < len(toks):
        t = toks[i].upper()
        if t == "AS":
            d["as"] = toks[i + 1]; i += 2
        elif t in ("AT", "IN"):
            d["at"] = (t == "AT"); d["where"] = toks[i + 1]; i += 2
        elif t == "BEFORE":
            d["before"] += parse_names(toks[i + 1]); i += 2
        elif t == "AFTER":
            d["after"] += parse_names(toks[i + 1]); i += 2
        elif t == "WHILE":
            d["while"] += parse_names(toks[i + 1]); i += 2
        elif t == "IF":
            d["if"] += parse_names(toks[i + 1]); i += 2
        else:
            i += 1
    for line in body.split("\n"):
        line = line.strip().rstrip(";")
        m = re.match(r"(?i)(LANG|LANGUAGE|OPTIONS?|STORAGE|SYNCS?|TRIGGERS?|READS|WRITES|TAGS)\s*:\s*(.*)", line)
        if not m:
            continue
        key = m.group(1).upper()
        vals = [x for x in re.split(r"[\s,]+", m.group(2).strip()) if x]
        if key in ("LANG", "LANGUAGE"):
            d["lang"] = vals[0].upper() if vals else "C"
        elif key.startswith("OPTION"):
            d["options"] += [v.upper() for v in vals]
        elif key == "STORAGE":
            d["storage"] += vals
        elif key.startswith("SYNC"):
            d["sync"] += vals
        elif key.startswith("TRIGGER"):
            d["triggers"] += vals
    return d

# ----------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------

class Thorn:
    def __init__(self, name, path, infra):
        self.name = name
        self.path = path
        self.infra = infra
        iface = parse_interface(name, read(os.path.join(path, "interface.ccl")))
        self.impl = iface["implements"] or name
        self.inherits = iface["inherits"]
        self.friends = iface["friends"]
        self.groups = iface["groups"]
        for g in self.groups:
            g.impl = self.impl
        pinfo = parse_param(name, read(os.path.join(path, "param.ccl")))
        self.params = pinfo["params"]
        for p in self.params:
            p.impl = self.impl
        self.uses = pinfo["uses"]
        self.schedule = parse_schedule(read(os.path.join(path, "schedule.ccl")))
        self.sources = []
        mk = read(os.path.join(path, "src", "make.code.defn"))
        m = re.search(r"SRCS\s*=\s*((?:.*\\\n)*.*)", mk)
        if m:
            self.sources = [s for s in re.split(r"[\s\\]+", m.group(1)) if s]
        self.extra_sources = add_module_providers(os.path.join(path, "src"), self.sources)
        self.sources += self.extra_sources


def add_module_providers(srcdir, sources):
    """Fortran files that define modules USEd by listed sources but are not
    themselves listed in make.code.defn (Cactus picked these up from stale
    object files or a local edit); add them so the build is self-contained."""
    def fortran_text(f):
        try:
            return open(os.path.join(srcdir, f), errors="replace").read()
        except OSError:
            return ""
    if not os.path.isdir(srcdir):
        return []
    provides = {}
    for f in sorted(os.listdir(srcdir)):
        if f.lower().endswith((".f90", ".f")):
            for mm in re.finditer(r"^\s*module\s+(\w+)\s*$", fortran_text(f), re.I | re.M):
                provides.setdefault(mm.group(1).lower(), f)
    have = set(sources)
    defined = set()
    for f in sources:
        for mm in re.finditer(r"^\s*module\s+(\w+)\s*$", fortran_text(f), re.I | re.M):
            defined.add(mm.group(1).lower())
    extra = []
    todo = [f for f in sources if f.lower().endswith((".f90", ".f"))]
    while todo:
        f = todo.pop()
        for mm in re.finditer(r"^\s*use\s+(\w+)", fortran_text(f), re.I | re.M):
            mod = mm.group(1).lower()
            if mod in defined or mod not in provides:
                continue
            g = provides[mod]
            if g not in have:
                have.add(g)
                extra.append(g)
                todo.append(g)
                for m2 in re.finditer(r"^\s*module\s+(\w+)\s*$", fortran_text(g), re.I | re.M):
                    defined.add(m2.group(1).lower())
    for g in extra:
        print("cclgen: note: adding %s (provides a module used by listed sources)" % os.path.join(srcdir, g))
    return extra


def lc(s):
    return s.lower()


class Model:
    def __init__(self, thorn_dirs):
        self.thorns = []
        for path, infra in thorn_dirs:
            name = os.path.basename(path.rstrip("/"))
            self.thorns.append(Thorn(name, path, infra))
        # Cactus binds thorns in (case-sensitive ASCII) alphabetical order; this
        # determines tie-breaking in schedule sorting.
        self.thorns.sort(key=lambda t: t.name)
        self.by_impl = {lc(t.impl): t for t in self.thorns}
        self.by_name = {lc(t.name): t for t in self.thorns}
        gid = 0
        self.groups = []
        for t in self.thorns:
            for g in t.groups:
                g.gid = gid
                gid += 1
                self.groups.append(g)
        self.params = [p for t in self.thorns for p in t.params]

    def thorn_of(self, implname):
        return self.by_impl.get(lc(implname)) or self.by_name.get(lc(implname))

    def inherit_closure(self, t):
        seen, stack = [], list(t.inherits)
        while stack:
            x = stack.pop()
            tt = self.thorn_of(x)
            if tt is None or tt in seen:
                continue
            seen.append(tt)
            stack += tt.inherits
        return seen

    def friend_set(self, t):
        fr = set()
        for x in t.friends:
            tt = self.thorn_of(x)
            if tt:
                fr.add(tt)
        for o in self.thorns:
            if any(self.thorn_of(x) is t for x in o.friends):
                fr.add(o)
        return fr

    def visible_groups(self, t):
        vis = list(t.groups)
        inh = self.inherit_closure(t)
        fr = self.friend_set(t)
        for o in self.thorns:
            if o is t:
                continue
            for g in o.groups:
                if g.access == "public" and o in inh:
                    vis.append(g)
                elif g.access == "protected" and o in fr:
                    vis.append(g)
                elif g.access == "public" and o in fr:
                    vis.append(g)
        # stable, by gid
        seen = set()
        out = []
        for g in sorted(vis, key=lambda g: g.gid):
            if g.gid not in seen:
                seen.add(g.gid)
                out.append(g)
        return out

    def resolve_group(self, t, name):
        """Resolve a group name used in thorn t (schedule STORAGE/SYNC)."""
        tl = None
        m = re.match(r"(.*)\[(\d+)\]$", name)
        if m:
            name, tl = m.group(1), int(m.group(2))
        if "::" in name:
            imp, gname = name.split("::", 1)
            tt = self.thorn_of(imp)
            if tt:
                for g in tt.groups:
                    if lc(g.name) == lc(gname):
                        return g, tl
            raise KeyError("%s: unknown group %s" % (t.name, name))
        for g in self.visible_groups(t):
            if lc(g.name) == lc(name):
                return g, tl
        raise KeyError("%s: unknown group %s" % (t.name, name))

    def visible_params(self, t):
        """Return list of (param, local_name)."""
        res = [(p, p.name) for p in t.params]
        for imp, typ, name in t.uses:
            src = self.thorn_of(imp) if imp else None
            if src is None:
                print("warning: %s uses %s::%s but thorn not found" % (t.name, imp, name), file=sys.stderr)
                continue
            for p in src.params:
                if lc(p.name) == lc(name):
                    res.append((p, p.name))
                    break
            else:
                print("warning: %s uses unknown %s::%s" % (t.name, imp, name), file=sys.stderr)
        for o in self.thorns:
            for p in o.params:
                if p.access == "global" and o is not t:
                    res.append((p, p.name))
        return res

# ----------------------------------------------------------------------------
# Code emission
# ----------------------------------------------------------------------------

CTYPE = {"REAL": "CCTK_REAL", "INT": "CCTK_INT", "BOOLEAN": "CCTK_INT",
         "KEYWORD": "const char *", "STRING": "const char *"}
FTYPE = {"REAL": "REAL*8", "INT": "INTEGER*4", "BOOLEAN": "INTEGER*4",
         "KEYWORD": "INTEGER*8", "STRING": "INTEGER*8"}
VTYPE_C = {"REAL": "CCTK_REAL", "INT": "CCTK_INT", "COMPLEX": "CCTK_COMPLEX",
           "BYTE": "CCTK_BYTE", "CHAR": "CCTK_CHAR"}
VTYPE_F = {"REAL": "REAL*8", "INT": "INTEGER*4", "COMPLEX": "COMPLEX*16",
           "BYTE": "INTEGER*1", "CHAR": "CHARACTER"}
VTYPE_CODE = {"REAL": "CCTK_VARIABLE_REAL", "INT": "CCTK_VARIABLE_INT",
              "COMPLEX": "CCTK_VARIABLE_COMPLEX", "BYTE": "CCTK_VARIABLE_BYTE",
              "CHAR": "CCTK_VARIABLE_CHAR"}


def param_sort_key(p):
    # 8-byte members first so C struct layout == Fortran COMMON layout
    return 0 if p.ptype in ("REAL", "KEYWORD", "STRING") else 1


def struct_name(t):
    return "cctki_par_" + lc(t.name) + "_"


def c_str(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n") + '"'


def tl_count_expr(g):
    return g.timelevels


def scheduled_c_routines(stmts):
    out = set()
    for st in stmts:
        if st[0] == "sched":
            d = st[1]
            if not d["group"] and (d["lang"] or "C") != "FORTRAN":
                out.add(d["name"])
        elif st[0] == "if":
            out |= scheduled_c_routines(st[2])
            out |= scheduled_c_routines(st[3])
    return out


ALIAS_TYPES = {"CCTK_INT": "CCTK_INT", "CCTK_REAL": "CCTK_REAL", "CCTK_POINTER": "CCTK_POINTER",
               "CCTK_POINTER_TO_CONST": "CCTK_POINTER_TO_CONST", "CCTK_STRING": "CCTK_STRING", "VOID": "void"}


def parse_aliases(text):
    """Return (prototypes, provides) from an interface.ccl:
    prototypes: name -> (rettype, [(ctype, argname)]); provides: alias -> (provider, language)."""
    text = re.sub(r"#.*", "", text)
    text = re.sub(r"\\\n", " ", text)
    protos = {}
    for m in re.finditer(r"(?im)^\s*(\w+)\s+FUNCTION\s+(\w+)\s*\(([^)]*)\)", text):
        ret, name, args = m.group(1).upper(), m.group(2), m.group(3).strip()
        alist = []
        if args:
            for k, a in enumerate(args.split(",")):
                w = a.split()
                base = ALIAS_TYPES.get(w[0].upper(), w[0])
                isarr = any(x.upper() == "ARRAY" for x in w)
                inout = [x.upper() for x in w if x.upper() in ("IN", "OUT", "INOUT")]
                aname = w[-1] if len(w) > 1 and w[-1].upper() not in ("IN", "OUT", "INOUT", "ARRAY") else "a%d" % k
                if isarr:
                    ctype = ("const " if inout == ["IN"] else "") + base + " *"
                elif inout and inout[0] in ("OUT", "INOUT"):
                    ctype = base + " *"
                else:
                    ctype = base
                alist.append((ctype, aname))
        protos[name] = (ALIAS_TYPES.get(ret, ret), alist)
    provides = {}
    for m in re.finditer(r"(?i)PROVIDES\s+FUNCTION\s+(\w+)\s+WITH\s+(\w+)\s+LANGUAGE\s+(\w+)", text):
        provides[m.group(1)] = (m.group(2), m.group(3).upper())
    return protos, provides


def emit_alias_wrappers(model, outdir):
    lines = ["/* generated by cclgen.py: function aliasing wrappers - do not edit */",
             '#include "cctk.h"', ""]
    for t in model.thorns:
        if t.infra:
            continue
        protos, provides = parse_aliases(read(os.path.join(t.path, "interface.ccl")))
        for alias, (prov, lang) in sorted(provides.items()):
            if alias not in protos:
                print("cclgen: warning: no prototype for provided function %s" % alias)
                continue
            if lang != "C":
                print("cclgen: warning: %s provided in %s is not supported" % (alias, lang))
                continue
            ret, args = protos[alias]
            plist = ", ".join("%s %s" % (ct, n) for ct, n in args) or "void"
            call = ", ".join(n for _, n in args)
            lines.append("%s %s(%s);" % (ret, prov, plist))
            lines.append("%s %s(%s) { %s%s(%s); }" % (ret, alias, plist, "" if ret == "void" else "return ", prov, call))
            lines.append("")
    write_if_changed(os.path.join(outdir, "common", "cctki_aliases.c"), "\n".join(lines))


def emit(model, outdir):
    os.makedirs(os.path.join(outdir, "common"), exist_ok=True)
    W = lambda path, s: write_if_changed(os.path.join(outdir, path), s)

    # ---- parameters ----
    h = ["/* generated by cclgen.py - do not edit */", "#ifndef CCTKI_PARAMS_H", "#define CCTKI_PARAMS_H",
         '#include "cctk_Types.h"', ""]
    for t in model.thorns:
        ps = sorted(t.params, key=param_sort_key)
        t.sorted_params = ps
        h.append("struct %s_t {" % struct_name(t))
        if not ps:
            h.append("  CCTK_REAL cctki_dummy;")
        for p in ps:
            h.append("  %s %s;" % (CTYPE[p.ptype], p.name))
        h.append("};")
        h.append("extern struct %s_t %s;" % (struct_name(t), struct_name(t)))
    h += ["", "#endif", ""]
    W("common/cctki_params.h", "\n".join(h))

    c = ["/* generated by cclgen.py - do not edit */", '#include <stddef.h>', '#include "cctki_params.h"',
         '#include "cctki_runtime.h"', ""]
    for t in model.thorns:
        c.append("struct %s_t %s;" % (struct_name(t), struct_name(t)))
    c.append("")
    c.append("const cctki_param_desc CCTKi_param_table[] = {")
    for t in model.thorns:
        for p in t.params:
            ranges = "".join("%s, %s, " % (c_str(r), c_str(d)) for r, d in p.ranges)
            c.append("  {%s, %s, %s, CCTKI_PT_%s, %s, %s, %s, %s, %s, &%s.%s, %d, (const char *[]){%sNULL}}," % (
                c_str(t.name), c_str(t.impl), c_str(p.name), p.ptype, c_str(p.access), c_str(p.default or ""),
                c_str(p.desc), c_str(p.accumulator or ""), c_str(p.accumulator_base or ""),
                struct_name(t), p.name, 1 if p.steerable in ("always", "recover") else 0, ranges))
    c.append("  {NULL}")
    c.append("};")
    W("common/cctki_params.c", "\n".join(c) + "\n")

    # ---- groups ----
    gh = ["/* generated by cclgen.py - do not edit */", "#ifndef CCTKI_GROUPS_H", "#define CCTKI_GROUPS_H"]
    for g in model.groups:
        gh.append("#define CCTKI_GID_%s__%s %d" % (g.thorn, g.name, g.gid))
    gh.append("#define CCTKI_NUM_GROUPS %d" % len(model.groups))
    gh.append("#endif")
    W("common/cctki_groups.h", "\n".join(gh) + "\n")

    # ---- thorn table ----
    tt = ["/* generated by cclgen.py - do not edit */", '#include "cctki_runtime.h"', ""]
    for t in model.thorns:
        tt.append("void CCTKi_BindingsThorn_%s(void);" % t.name)
        tt.append("void CCTKi_BindingsGroups_%s(void);" % t.name)
    tt.append("const cctki_thorn_desc CCTKi_thorn_table[] = {")
    for t in model.thorns:
        tt.append("  {%s, %s, %d, CCTKi_BindingsGroups_%s, CCTKi_BindingsThorn_%s}," % (
            c_str(t.name), c_str(t.impl), 1 if t.infra else 0, t.name, t.name))
    tt.append("  {NULL}")
    tt.append("};")
    W("common/cctki_thorns.c", "\n".join(tt) + "\n")

    # ---- per thorn ----
    schema = {"thorns": []}
    for t in model.thorns:
        emit_thorn(model, t, outdir)
        schema["thorns"].append({
            "thorn": t.name, "implementation": t.impl, "infrastructure": t.infra,
            "params": [{
                "name": p.name, "type": p.ptype, "access": p.access, "default": p.default,
                "description": p.desc, "ranges": [{"range": r, "desc": d} for r, d in p.ranges],
                "steerable": p.steerable, "accumulator": bool(p.accumulator or p.accumulator_base)}
                for p in t.params],
            "groups": [{"name": g.name, "type": g.gtype, "vars": g.vars, "access": g.access,
                        "timelevels": g.timelevels, "vector": g.vector, "desc": g.desc}
                       for g in t.groups if g.gtype == "GF" or g.gtype == "SCALAR"]})
    W("params_schema.json", json.dumps(schema, indent=1))


def write_if_changed(path, s):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if os.path.exists(path):
        with open(path) as f:
            if f.read() == s:
                return
    with open(path, "w") as f:
        f.write(s)


def fortran_vars(model, t):
    """Ordered list of (name, decl, cexpr) for Fortran argument lists."""
    out = []
    for g in model.visible_groups(t):
        if g.vector is not None or g.gtype == "ARRAY":
            continue  # not passed to Fortran (MoL-internal only)
        try:
            ntl = int(g.timelevels)
        except ValueError:
            ntl = 1
        ntl = min(max(ntl, 1), 3)
        for k, v in enumerate(g.vars):
            for tl in range(ntl):
                nm = v + "_p" * tl
                if g.gtype == "GF":
                    decl = "%s %s(cctk_ash1,cctk_ash2,cctk_ash3)" % (VTYPE_F[g.vtype], nm)
                else:
                    decl = "%s %s" % (VTYPE_F[g.vtype], nm)
                out.append((nm, decl, "CCTKi_VarDataPtrFortran(cctkGH, %d, %d, %d)" % (g.gid, k, tl)))
    return out


def emit_thorn(model, t, outdir):
    inc = os.path.join(outdir, t.name, "include")
    os.makedirs(inc, exist_ok=True)
    W = lambda name, s: write_if_changed(os.path.join(outdir, t.name, name), s)

    # ---------- cctk_Arguments.h ----------
    cdecl = []
    for g in model.visible_groups(t):
        ctype = VTYPE_C[g.vtype]
        try:
            ntl = int(g.timelevels)
        except ValueError:
            ntl = 1
        ntl = min(max(ntl, 1), 3)
        if g.vector is not None:
            cdecl.append("%s *const %s CCTK_ATTRIBUTE_UNUSED = (%s *)CCTKI_VARDATA(cctkGH, %d, 0, 0);" % (
                ctype, g.name, ctype, g.gid))
            continue
        for k, v in enumerate(g.vars):
            for tl in range(ntl):
                nm = v + "_p" * tl
                cdecl.append("%s *const %s CCTK_ATTRIBUTE_UNUSED = (%s *)CCTKI_VARDATA(cctkGH, %d, %d, %d);" % (
                    ctype, nm, ctype, g.gid, k, tl))
    fv = fortran_vars(model, t)
    a = ["/* generated by cclgen.py for thorn %s - do not edit */" % t.name,
         "#ifndef CCTK_ARGUMENTS_H", "#define CCTK_ARGUMENTS_H", "",
         "#ifdef FCODE",
         "#define CCTK_ARGUMENTS _CCTK_FARGUMENTS" + "".join(", " + n for n, _, _ in fv),
         "#define DECLARE_CCTK_ARGUMENTS _DECLARE_CCTK_FARGUMENTS" + "".join("; " + d for _, d, _ in fv),
         "#define CCTK_PASS_FTOF CCTK_ARGUMENTS",
         "#define DECLARE_CCTK_ARGUMENTS_CHECKED(f) DECLARE_CCTK_ARGUMENTS",
         "#else",
         "#include \"cctk.h\"",
         "#define CCTK_ARGUMENTS cGH *const cctkGH",
         "#define CCTK_PASS_CTOC cctkGH",
         "#define DECLARE_CCTK_ARGUMENTS _DECLARE_CCTK_CARGUMENTS \\"]
    for d in cdecl:
        a.append("  " + d + " \\")
    a.append("  CCTKI_DECLARE_END")
    a.append("#define DECLARE_CCTK_ARGUMENTS_CHECKED(f) DECLARE_CCTK_ARGUMENTS")
    croutines = sorted(scheduled_c_routines(t.schedule))
    if croutines:
        a.append("#ifdef __cplusplus")
        a.append('extern "C" {')
        for r in croutines:
            a.append("void %s(cGH *const cctkGH);" % r)
        a.append("}")
        a.append("#endif")
    a += ["#endif", "", "#endif", ""]
    write_if_changed(os.path.join(inc, "cctk_Arguments.h"), "\n".join(a))

    # ---------- cctk_Parameters.h ----------
    vis = model.visible_params(t)
    seen = set()
    cpar = []
    used_by_thorn = {}
    for p, local in vis:
        if lc(local) in seen:
            continue
        seen.add(lc(local))
        owner = model.by_name[lc(p.thorn)]
        cpar.append("%s const %s CCTK_ATTRIBUTE_UNUSED = %s.%s;" % (CTYPE[p.ptype], local, struct_name(owner), p.name))
        used_by_thorn.setdefault(owner.name, set()).add(p.name)
    fpar = []
    for owner in model.thorns:
        names = used_by_thorn.get(owner.name)
        if not names:
            continue
        members = []
        for idx, p in enumerate(owner.sorted_params):
            nm = p.name if p.name in names else "cctkd_%s_%d" % (lc(owner.name), idx)
            fpar.append("%s %s" % (FTYPE[p.ptype], nm))
            members.append(nm)
        fpar.append("COMMON /%s/ %s" % (struct_name(owner)[:-1], ", ".join(members)))
    pr = ["/* generated by cclgen.py for thorn %s - do not edit */" % t.name,
          "#ifndef CCTK_PARAMETERS_H", "#define CCTK_PARAMETERS_H",
          "#ifdef FCODE",
          "#define DECLARE_CCTK_PARAMETERS " + "; ".join(fpar + ["INTEGER CCTKi_FEquals", "EXTERNAL CCTKi_FEquals"]),
          "#else",
          '#include "cctki_params.h"',
          "#define DECLARE_CCTK_PARAMETERS \\"]
    for d in cpar:
        pr.append("  " + d + " \\")
    pr += ["  CCTKI_DECLARE_END", "#endif", "#endif", ""]
    write_if_changed(os.path.join(inc, "cctk_Parameters.h"), "\n".join(pr))

    fn = ["/* generated by cclgen.py for thorn %s */" % t.name,
          "#ifndef CCTK_FUNCTIONS_H", "#define CCTK_FUNCTIONS_H",
          "#ifdef FCODE", "#define DECLARE_CCTK_FUNCTIONS", "#else",
          '#include "cctki_aliased.h"', "#define DECLARE_CCTK_FUNCTIONS", "#endif", "#endif", ""]
    write_if_changed(os.path.join(inc, "cctk_Functions.h"), "\n".join(fn))
    th = ["/* generated */", "#ifndef CCTKI_THORN_H", "#define CCTKI_THORN_H",
          '#define CCTK_THORNSTRING "%s"' % t.name, '#define CCTK_IMPLEMENTATIONSTRING "%s"' % t.impl,
          "#endif", ""]
    write_if_changed(os.path.join(inc, "cctki_thorn.h"), "\n".join(th))

    # ---------- bindings: groups, schedule, fortran wrappers ----------
    b = ["/* generated by cclgen.py for thorn %s - do not edit */" % t.name,
         "#include <stdlib.h>", '#include "cctk.h"', '#include "cctk_Parameters.h"', '#include "cctki_runtime.h"', ""]
    # groups (registered at runtime so vector/array sizes may depend on parameters)
    b.append("void CCTKi_BindingsGroups_%s(void)" % t.name)
    b.append("{")
    b.append("  DECLARE_CCTK_PARAMETERS")
    for g in t.groups:
        names = "".join("%s, " % c_str(v) for v in g.vars)
        size = "(const char *[]){%sNULL}" % "".join(c_str(s) + ", " for s in (g.size or []))
        sizevals = "(int[]){%s0}" % "".join("(int)(%s), " % s for s in (g.size or []))
        vec = "(int)(%s)" % g.vector if g.vector is not None else "-1"
        b.append("  CCTKi_RegisterGroup(%d, %s, %s, %s, %s, %s, CCTK_GF_TYPE_%s, %s, %d, (int)(%s), %s, %s, %s, (const char *[]){%sNULL}, %s);" % (
            g.gid, c_str(t.name), c_str(t.impl), c_str(g.name), c_str(g.access), VTYPE_CODE[g.vtype], g.gtype,
            c_str(g.distrib), g.dim, g.timelevels, vec, sizevals, c_str(g.tags), names, c_str(g.desc)))
    b.append("}")
    b.append("")

    fortran_routines = set()
    c_routines = set()

    def collect(stmts):
        for s in stmts:
            if s[0] == "sched":
                d = s[1]
                if not d["group"]:
                    if (d["lang"] or "C") == "FORTRAN":
                        fortran_routines.add(d["name"])
                    else:
                        c_routines.add(d["name"])
            elif s[0] == "if":
                collect(s[2]); collect(s[3])
    collect(t.schedule)

    for r in sorted(c_routines):
        b.append("void %s(cGH *const cctkGH);" % r)
    if fortran_routines:
        fargs_c = []
        for n, d, e in fortran_vars(model, t):
            fargs_c.append(e)
        for r in sorted(fortran_routines):
            b.append("void CCTK_FNAME(%s)();" % r)
            b.append("static void CCTKi_FW_%s(cGH *const cctkGH)" % r)
            b.append("{")
            b.append("  CCTKI_FORTRAN_PREAMBLE")
            b.append("  CCTK_FNAME(%s)(CCTKI_FORTRAN_CARGS%s);" % (r, "".join(", " + e for e in fargs_c)))
            b.append("}")
    b.append("")

    def group_ref(name):
        g, tl = model.resolve_group(t, name)
        return "%d, %d" % (g.gid, -1 if tl is None else tl)

    def emit_stmts(stmts, ind):
        out = []
        for s in stmts:
            if s[0] == "storage":
                for n in s[1]:
                    out.append(ind + "CCTKi_ScheduleStorage(%s);" % group_ref(n))
            elif s[0] == "if":
                out.append(ind + "if (%s) {" % s[1])
                out += emit_stmts(s[2], ind + "  ")
                if s[3]:
                    out.append(ind + "} else {")
                    out += emit_stmts(s[3], ind + "  ")
                out.append(ind + "}")
            elif s[0] == "sched":
                d = s[1]
                lst = lambda L: "(const char *[]){%sNULL}" % "".join(c_str(x) + ", " for x in L)
                stor = "(int[]){%s-1}" % "".join(group_ref(x) + ", " for x in d["storage"])
                syn = "(int[]){%s-1}" % "".join("%d, " % model.resolve_group(t, x)[0].gid for x in d["sync"])
                if d["group"]:
                    func = "NULL"
                    lang = "NULL"
                elif (d["lang"] or "C") == "FORTRAN":
                    func = "CCTKi_FW_%s" % d["name"]
                    lang = '"Fortran"'
                else:
                    func = d["name"]
                    lang = '"C"'
                out.append(ind + "CCTKi_ScheduleItem(%d, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s);" % (
                    1 if d["group"] else 0, c_str(d["name"]), c_str(d["as"] or d["name"]), 1 if d["at"] else 0,
                    c_str(d["where"]), lst(d["before"]), lst(d["after"]), lst(d["while"]), lst(d["if"]),
                    lst(d["options"]), stor, syn, lang, func, c_str(d["desc"])))
        return out

    b.append("void CCTKi_BindingsThorn_%s(void)" % t.name)
    b.append("{")
    b.append("  DECLARE_CCTK_PARAMETERS")
    b.append('  CCTKi_ScheduleSetThorn("%s", "%s");' % (t.name, t.impl))
    b += emit_stmts(t.schedule, "  ")
    b.append("}")
    W("cctki_bindings_%s.c" % t.name, "\n".join(b) + "\n")
    W("sources.txt", "\n".join(t.sources) + "\n")


def main():
    if len(sys.argv) < 3:
        print("usage: cclgen.py OUTDIR THORNDIR... [--infra INFRADIR...]")
        sys.exit(1)
    outdir = sys.argv[1]
    dirs = []
    infra = False
    for a in sys.argv[2:]:
        if a == "--infra":
            infra = True
            continue
        dirs.append((a, infra))
    model = Model(dirs)
    emit(model, outdir)
    emit_alias_wrappers(model, outdir)
    print("cclgen: %d thorns, %d groups, %d parameters" % (len(model.thorns), len(model.groups), len(model.params)))


if __name__ == "__main__":
    main()
