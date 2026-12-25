"""One-off: turn chk_orthorombic() and chk_monoclinic() of pgrp.c into rule tables."""
import re, sys
src = re.sub(r'/\*.*?\*/', '', open(sys.argv[1]).read(), flags=re.S)
LAT = {'TRICLINIC':'Triclinic','MONOCLINIC_P':'MonoclinicP','MONOCLINIC_A':'MonoclinicA','ORTHOROMBIC_P':'OrthorhombicP',
 'ORTHOROMBIC_I':'OrthorhombicI','ORTHOROMBIC_C':'OrthorhombicC','ORTHOROMBIC_A':'OrthorhombicA','ORTHOROMBIC_F':'OrthorhombicF',
 'TETRAGONAL_P':'TetragonalP','TETRAGONAL_I':'TetragonalI','RHOMBOHEDRAL':'Rhombohedral','HEXAGONAL':'Hexagonal',
 'CUBIC_P':'CubicP','CUBIC_I':'CubicI','CUBIC_F':'CubicF'}
def num(v):
    v = v.strip()
    m = re.fullmatch(r'(-?)(\d+)\./(\d+)', v)
    if m: return f'{m.group(1)}{m.group(2)}.0 / {m.group(3)}.0'
    if v.endswith('.'): v += '0'
    return v
def body(name):
    i = src.index('int  ' + name); j = src.index('\n}\n', i)
    return src[i:j].split('\n')
def convert(name, start_marker):
    lines = body(name)
    k = next(i for i, l in enumerate(lines) if start_marker in l)
    rules = []; wrapper = None; wrap_to = None; pattern = None; pending = []; branch = None; to = None
    tn = []; depth_pattern = False; acc = ''; in_nonzero = False
    i = k
    while i < len(lines):
        l = re.sub(r'/\*.*?\*/', '', lines[i]).strip(); i += 1
        if not l: continue
        if acc:
            l = acc + ' ' + l; acc = ''
        if l.startswith('if(') and l.count('(') != l.count(')'):
            acc = l; continue
        m = re.fullmatch(r'if\( lat==(HEXAGONAL|RHOMBOHEDRAL) \) \{', l)
        if m and pattern is None:
            wrapper = m.group(1); continue
        m = re.fullmatch(r'\*lat_new=(\w+);', l)
        if m:
            v = m.group(1)
            if branch is not None and branch[1]:      # inside braces of a lattice branch
                to = v
            elif branch is not None:                  # single statement after a lattice condition
                pending.append((branch[0], v)); branch = None
            elif wrapper and pattern is None: wrap_to = v
            elif v == '0': pass
            else: raise SystemExit('unexpected ' + l)
            continue
        if l.startswith('if(') and 'ind[' in l:
            alts = []
            for alt in l[3:].rsplit(')', 1)[0].split('||'):
                items = re.findall(r'ind\[(\d)\]==(\w+)', alt)
                assert [int(a) for a, _ in items] == list(range(1, len(items) + 1)), l
                alts.append([b for _, b in items])
            pattern = alts; pending = []; assert l.endswith('{'), l; continue
        m = re.fullmatch(r'if\((.*)\)\s*\*lat_new=(\w+);', l)
        if m and 'lat==' in m.group(1):
            pending.append((re.findall(r'lat==(\w+)', m.group(1)), m.group(2))); continue
        if l.startswith('if(') and 'lat==' in l and 'lat_new' not in l:
            lats = re.findall(r'lat==(\w+)', l)
            branch = (lats, l.endswith('{')); continue
        if l == 'if( *lat_new != 0 ) {': in_nonzero = True; continue
        if l in ('else', ): continue
        if l.startswith('Tnew'):
            tn += [num(v) for v in re.findall(r'=\s*([^;]+);', l)]; continue
        if l == 'return(1);':
            assert len(tn) == 9, tn
            t = tn; tn = []
            if in_nonzero:
                for lats, v in pending: rules.append((pattern, lats, v, t))
            elif branch is not None:
                rules.append((pattern, branch[0], to, t))
            else:
                rules.append((pattern, [wrapper], wrap_to, t))
            continue
        if l == '}':
            if in_nonzero: in_nonzero = False
            elif branch is not None and branch[1]: branch = None; to = None
            elif pattern is not None: pattern = None; pending = []
            elif wrapper: wrapper = None; wrap_to = None
            continue
        if l in ('return(0);',): continue
        raise SystemExit('not understood: ' + l)
    return rules
def emit(const, rules):
    out = [f'pub(crate) const {const}: [Rule; {len(rules)}] = [']
    for pattern, lats, to, t in rules:
        pats = ', '.join('&[' + ', '.join(p.upper() for p in alt) + ']' for alt in pattern)
        frm = ', '.join(LAT[x] for x in lats)
        tov = 'None' if to == 'lat' else f'Some({LAT[to]})'
        out.append(f'    Rule {{ patterns: &[{pats}], from: &[{frm}], to: {tov}, basis: [[{t[0]}, {t[1]}, {t[2]}], [{t[3]}, {t[4]}, {t[5]}], [{t[6]}, {t[7]}, {t[8]}]] }},')
    out.append('];')
    return '\n'.join(out)
print(emit('ORTHORHOMBIC_RULES', convert('chk_orthorombic', 'if( lat==HEXAGONAL ) {')))
print()
print(emit('MONOCLINIC_RULES', convert('chk_monoclinic', 'if( lat==HEXAGONAL ) {')))
