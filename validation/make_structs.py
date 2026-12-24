#!/usr/bin/env python3
"""Write synthetic test structures: make_structs.py DIR

g*  one crystal per subgroup of the cubic (c) and hexagonal (h) point groups: an atom on the
    symmetry centre plus the orbit of a general point, so the centre has exactly that symmetry.
    Variants: centre moved off the origin (s), face or body centred lattice (F, B).
l*  every lattice type with low-symmetry contents, including all monoclinic settings.
m*  equivalent atoms listed as different ones, and different ones listed as equivalent.
"""
import itertools, math, os, random, sys

out = sys.argv[1]; os.makedirs(out, exist_ok=True)
ONE = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
mul = lambda a, b: tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)) for i in range(3))
app = lambda a, v: tuple(sum(a[i][k] * v[k] for k in range(3)) for i in range(3))

def close(gens):
    g = {ONE}; new = [ONE]
    while new:
        x = new.pop()
        for y in gens:
            z = mul(x, y)
            if z not in g: g.add(z); new.append(z)
    return frozenset(g)

def subgroups(full):
    cyc = {close([x]) for x in full}; found = set(cyc); todo = list(cyc)
    while todo:
        h = todo.pop()
        for x in full:
            if x not in h:
                k = close(list(h) + [x])
                if k not in found: found.add(k); todo.append(k)
    return sorted(found, key=lambda g: (len(g), sorted(g)))

cubic = [tuple(tuple(s[i] * (p[i] == j) for j in range(3)) for i in range(3))
         for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
hexagonal = close([((1, -1, 0), (1, 0, 0), (0, 0, 1)), ((0, 1, 0), (1, 0, 0), (0, 0, 1)), ((-1, 0, 0), (0, -1, 0), (0, 0, -1))])

def write(name, lattice, cell, sites):
    """sites: (name, Z, RMT, positions)"""
    w = [f"{name}", f"{lattice:<4}LATTICE,NONEQUIV.ATOMS:{len(sites):3d}", "MODE OF CALC=RELA unit=bohr",
         "".join(f"{x:10.6f}" for x in cell)]
    for i, (el, z, rmt, pos) in enumerate(sites):
        for m, p in enumerate(pos):
            p = [round(x % 1, 8) % 1 for x in p]
            w.append(f"{'ATOM' if m == 0 else '    '}{-i-1:4d}: X={p[0]:10.8f} Y={p[1]:10.8f} Z={p[2]:10.8f}")
            if m == 0: w.append(f"          MULT={len(pos):2d}          ISPLIT= 8")
        w.append(f"{el:<10} NPT=  781  R0=0.00010000 RMT={rmt:10.4f}   Z:{z:5.1f}")
        w += ["LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000", " " * 20 + " 0.0000000 1.0000000 0.0000000",
              " " * 20 + " 0.0000000 0.0000000 1.0000000"]
    w.append("   0      NUMBER OF SYMMETRY OPERATIONS")
    open(f"{out}/{name}.struct", "w").write("\n".join(w) + "\n")

X = (0.11, 0.17, 0.29)
shift = lambda pos, c: [tuple(a + b for a, b in zip(p, c)) for p in pos]
orbit = lambda g, x: sorted({tuple(round(v, 10) for v in app(o, x)) for o in g})
for n, g in enumerate(subgroups(cubic)):
    cell = (20, 20, 20, 90, 90, 90); at = lambda c: [("Ti", 22, 1.6, shift([(0, 0, 0)], c)), ("O", 8, 1.0, shift(orbit(g, X), c))]
    write(f"gc{n:02d}_{len(g)}", "P", cell, at((0, 0, 0)))
    write(f"gc{n:02d}_{len(g)}s", "P", cell, at((0.25, 0.5, 0.125)))
    if n % 3 == 0: write(f"gc{n:02d}_{len(g)}F", "F", (30, 30, 30, 90, 90, 90), at((0, 0, 0)))
    if n % 3 == 1: write(f"gc{n:02d}_{len(g)}B", "B", (30, 30, 30, 90, 90, 90), at((0, 0, 0)))
for n, g in enumerate(subgroups(hexagonal)):
    at = lambda c: [("Ti", 22, 1.6, shift([(0, 0, 0)], c)), ("O", 8, 1.0, shift(orbit(g, (0.19, 0.07, 0.13)), c))]
    write(f"gh{n:02d}_{len(g)}", "H", (22, 22, 24, 90, 90, 120), at((0, 0, 0)))
    write(f"gh{n:02d}_{len(g)}s", "H", (22, 22, 24, 90, 90, 120), at((0, 0, 0.25)))

INV = ((-1, 0, 0), (0, -1, 0), (0, 0, -1)); d = lambda a, b, c: ((a, 0, 0), (0, b, 0), (0, 0, c))
low = {"1": [ONE], "i": [ONE, INV], "2mx": [ONE, INV, d(1, -1, -1), d(-1, 1, 1)], "2my": [ONE, INV, d(-1, 1, -1), d(1, -1, 1)],
       "2mz": [ONE, INV, d(-1, -1, 1), d(1, 1, -1)], "2x": [ONE, d(1, -1, -1)], "mz": [ONE, d(1, 1, -1)]}
cells = {"tric": ("P", (13, 14, 15, 81, 97, 105)), "ma": ("P", (13, 14, 15, 72, 90, 90)), "mb": ("P", (13, 14, 15, 90, 104, 90)),
         "mg": ("P", (13, 14, 15, 90, 90, 109)), "cxzm": ("CXZ", (17, 14, 19, 90, 90, 103)), "cxz": ("CXZ", (17, 14, 19, 90, 90, 90)),
         "cxy": ("CXY", (17, 19, 14, 90, 90, 90)), "cyz": ("CYZ", (14, 17, 19, 90, 90, 90)), "fo": ("F", (20, 22, 24, 90, 90, 90)),
         "bt": ("B", (16, 16, 27, 90, 90, 90)), "bo": ("B", (16, 18, 20, 90, 90, 90)), "ort": ("P", (13, 14, 15, 90, 90, 90)),
         "tet": ("P", (14, 14, 17, 90, 90, 90)), "r": ("R", (18, 18, 40, 90, 90, 120)), "h": ("H", (15, 15, 17, 90, 90, 120))}
fits = {"tric": "1 i", "ma": "1 i 2mx 2x", "mb": "1 i 2my", "mg": "1 i 2mz mz", "cxzm": "1 i 2mz mz", "r": "1 i", "h": "1 i 2mz mz"}
for c, (lat, cell) in cells.items():
    for k in fits.get(c, "1 i 2mx 2my 2mz 2x mz").split():
        write(f"l{c}_{k}", lat, cell, [("Ti", 22, 1.6, [(0, 0, 0)]), ("O", 8, 1.0, orbit(low[k], X))])
# screw axis and glide plane, where the translations are not zero
glide = lambda p: [p, (-p[0], -p[1], p[2] + 0.5)]
for c in ("mg", "ort", "cxzm", "cyz", "cxy", "tet"):
    write(f"l{c}_screw", cells[c][0], cells[c][1], [("Ti", 22, 1.6, glide((0.02, 0.05, 0))), ("O", 8, 1.0, glide(X))])
    write(f"l{c}_glide", cells[c][0], cells[c][1], [("Ti", 22, 1.6, [(0.02, 0.05, 0.1), (0.02, 0.55, 0.9)]), ("O", 8, 1.0, [X, (X[0], X[1] + 0.5, -X[2])])])

for c in ("cxzm", "cxz", "mg"):  # glide along a, perpendicular to c
    write(f"l{c}_aglide", cells[c][0], cells[c][1], [("Ti", 22, 1.6, [(0.02, 0.05, 0.1), (0.52, 0.05, 0.9)]), ("O", 8, 1.0, [X, (X[0] + 0.5, X[1], -X[2])])])

random.seed(1); groups = subgroups(cubic)
for n in range(12):
    g = groups[random.randrange(20, len(groups))]; o = orbit(g, X); k = len(o) // 2
    write(f"msplit{n:02d}", "P", (20, 20, 20, 90, 90, 90), [("Ti", 22, 1.6, [(0, 0, 0)]), ("O", 8, 1.0, o[:k]), ("O", 8, 1.0, o[k:])])
    bad = o[:-1] + [tuple(v + 0.013 for v in o[-1])]
    write(f"mmerge{n:02d}", "P", (20, 20, 20, 90, 90, 90), [("Ti", 22, 1.6, [(0, 0, 0)]), ("O1", 8, 1.0, bad)])
    write(f"mnamed{n:02d}", "P", (20, 20, 20, 90, 90, 90), [("Ti", 22, 1.6, [(0, 0, 0)]), ("O 1", 8, 1.0, o[:k]), ("O 2", 8, 1.0, o[k:])])
