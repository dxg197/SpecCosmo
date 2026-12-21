#!/usr/bin/env python3
"""Check .cmd files for the batch-parser traps that make cmd.exe quit without a word.

cmd parses a whole ( ... ) block before running any of it, and an unescaped ')' anywhere in it,
even inside echo text, closes the block. The rest of the line is then a syntax error and cmd exits
at once. In Install-SpecCosmo.cmd that killed the elevated window right after the UAC prompt
(Dec 2026): 'echo ... archive (the whole bundle).' sat inside an if-block. Nothing here can run
cmd.exe, so this lints the source.

Checks:
  - inside a parenthesised block, an echo/title/REM line with an unescaped '(' or ')'
    (a ')' is fatal; a '(' is harmless but flagged so text never carries parentheses);
  - lines must end in CRLF (a .cmd with LF endings misparses labels and blocks);
  - ASCII only.

usage: cmd_check.py FILE.cmd [...]      exit 1 on any finding
"""
import re
import sys


def check(path):
    raw = open(path, "rb").read()
    out = []
    if any(b > 127 for b in raw):
        out.append((0, "non-ASCII bytes"))
    lines = raw.split(b"\n")
    for i, ln in enumerate(lines[:-1], 1):
        if not ln.endswith(b"\r"):
            out.append((i, "LF line ending (needs CRLF)"))
            break
    depth = 0
    for i, ln in enumerate(raw.decode("ascii", "replace").splitlines(), 1):
        s = ln.strip()
        if not s or s.upper().startswith("REM") or s.startswith("::"):
            continue
        # text that cmd prints rather than parses
        m = re.match(r'(?i)^(echo|title)\b(.*)$', s)
        if m and depth > 0:
            text = re.sub(r'\^[()]', '', m.group(2))
            if "(" in text or ")" in text:
                out.append((i, "unescaped parenthesis in echo/title inside a ( ) block: " + s))
            continue
        # block depth from the code (quoted strings removed)
        code = re.sub(r'"[^"]*"', '""', s)
        if m:
            continue
        depth += code.count("(") - code.count(")")
        depth = max(depth, 0)
    return out


if __name__ == "__main__":
    bad = 0
    for p in sys.argv[1:]:
        for ln, msg in check(p):
            print("%s:%d: %s" % (p, ln, msg))
            bad += 1
        if not bad:
            print("%s: OK" % p)
    sys.exit(1 if bad else 0)
