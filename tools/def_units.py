#!/usr/bin/env python3
"""Extract Fortran unit -> file maps for every program from x_lapw. usage: def_units.py X_LAPW OUT_JSON"""
import json, re, sys
src = open(sys.argv[1], encoding='latin-1').read().split('\n')
start = next(i for i, l in enumerate(src) if l.startswith('case animxsf:'))
out, names, done = {}, [], False
for l in src[start:]:
    m = re.match(r'^case\s+(\w+):?', l)
    if m:
        if m.group(1) in out and out[m.group(1)] and m.group(1) == 'animxsf':
            break                       # second switch block = help texts
        if done: names, done = [], False
        names.append(m.group(1)); out.setdefault(m.group(1), [])
        continue
    if l.strip() == 'breaksw': done = True
    if l.lstrip().startswith('#'): continue
    for u in re.finditer(r"""(?:^\s*|["\s])(\d+)\s*,\s*'([^']+)'\s*,\s*'(\w+)'\s*,\s*'(\w+)'(?:\s*,\s*(-?\d+))?""", l):
        for n in names:
            out[n].append({'unit': int(u[1]), 'file': u[2], 'status': u[3], 'form': u[4], 'recl': int(u[5] or 0),
                           'conditional': 'echo' in l})
json.dump(out, open(sys.argv[2], 'w'), indent=1)
print(len(out), 'programs', sum(map(len, out.values())), 'unit mappings; empty:', [k for k, v in out.items() if not v])
