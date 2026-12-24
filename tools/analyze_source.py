#!/usr/bin/env python3
"""Static inventory of the extracted WIEN2k source tree (read-only).

usage: python3 -I analyze_source.py SRC_TREE OUT_JSON

Regex-based, not a compiler front end. Fixed-form continuation lines are joined for CALL
detection only; both arms of every #ifdef are counted.
"""
import collections, hashlib, json, os, re, sys
from concurrent.futures import ProcessPoolExecutor

EXT = ('.f', '.f90', '.frc', '.c', '.h', '.inc')
FORT = ('.f', '.f90', '.frc')
SKIP_DIR = re.compile(r'(^|/)(CVS|OLD|old|Old)(/|$)')
R = {
    'unit': re.compile(r'^\s*(?:(?:recursive|pure|elemental|integer|real|logical|complex|character|double\s+precision|double\s+complex)[\w\s*()=,]*?\s+)?(program|subroutine|function|module(?!\s+procedure))\s+(\w+)', re.I),
    'call': re.compile(r'\bcall\s+(\w+)', re.I),
    'common': re.compile(r'^\s*common\s*/\s*(\w+)\s*/', re.I),
    'use': re.compile(r'^\s*use\s*(?:,\s*\w+\s*::)?\s*(\w+)', re.I),
    'cpp': re.compile(r'^\s*#\s*(?:if|ifdef|ifndef|elif)\b(.*)'),
}
CPPWORD = re.compile(r'\b(?!defined\b)[A-Za-z_]\w*')

def scan(args):
    root, rel = args
    with open(os.path.join(root, rel), 'rb') as fh:
        raw = fh.read()
    text = raw.decode('latin-1')
    lines = text.splitlines()
    ext = os.path.splitext(rel)[1].lower()
    d = {'path': rel, 'pkg': rel.split('/')[0], 'ext': os.path.splitext(rel)[1], 'lines': len(lines),
         'code': 0, 'units': [], 'calls': [], 'common': [], 'use': [], 'cpp': [], 'goto': 0, 'omp': 0,
         'sha': hashlib.sha256(re.sub(rb'\s+', b'', raw).lower()).hexdigest()}
    if ext not in FORT:
        d['code'] = sum(bool(l.strip()) for l in lines)
        return d
    calls, com, use, cpp = collections.Counter(), set(), set(), set()
    fixed = ext != '.f90'
    for l in lines:
        m = R['cpp'].match(l)
        if m:
            cpp.update(CPPWORD.findall(m.group(1)))
            continue
        if re.match(r'^\s*[!cC*]?\$omp\b', l, re.I):
            d['omp'] += 1
            continue
        if not l.strip() or l.lstrip().startswith('!') or (fixed and l[0] in 'cC*' and not re.match(r'(call|common|complex|character|close|continue|contains|cycle|case)\b', l, re.I)):
            continue
        d['code'] += 1
        s = l.split('!')[0]
        m = R['unit'].match(s)
        if m and not re.match(r'\s*end\b', s, re.I):
            d['units'].append([m.group(1).lower(), m.group(2).lower()])
        calls.update(c.lower() for c in R['call'].findall(s))
        m = R['common'].match(s)
        if m: com.add(m.group(1).lower())
        m = R['use'].match(s)
        if m: use.add(m.group(1).lower())
        d['goto'] += len(re.findall(r'\bgo\s*to\b', s, re.I))
    d['calls'] = dict(calls); d['common'] = sorted(com); d['use'] = sorted(use); d['cpp'] = sorted(cpp)
    return d

def main():
    root, out = sys.argv[1:3]
    paths = []
    for dp, dn, fn in os.walk(root):
        rel = os.path.relpath(dp, root)
        if SKIP_DIR.search(rel):
            dn[:] = []
            continue
        for f in fn:
            if os.path.splitext(f)[1].lower() in EXT and os.path.isfile(os.path.join(dp, f)):
                paths.append(os.path.normpath(os.path.join(rel, f)))
    with ProcessPoolExecutor(12) as ex:
        files = sorted(ex.map(scan, [(root, p) for p in paths], chunksize=32), key=lambda f: f['path'])
    with open(out, 'w') as fh:
        json.dump(files, fh, separators=(',', ':'))
    print(len(files), 'files', sum(f['lines'] for f in files), 'lines', sum(f['code'] for f in files), 'non-comment lines')

if __name__ == '__main__':
    main()
