#!/usr/bin/env python3
"""The lines that `wienx kpath` adds for a crystal of lower symmetry than its lattice, tested by eigenvalues.

usage: validate_kpath_symmetry.py WORKDIR

WIEN2k has no program for this, so the test is a physical one and does not use the reasoning of WienX. For
every crystal (initialised by init_lapw of WIEN2k, potential of the starting density by `x lapw0`):

  1. `wienx kpath -lattice` gives the usual path of the lattice, `wienx kpath` the path for the crystal.
  2. Every line of the path of the lattice is turned by every matrix of -1, 0 and 1 that keeps the lengths and
     angles of the units of case.klist (found here, from the cell). These are all lines that the lattice
     cannot tell from the line.
  3. `wienx lapw1 -band` computes the eigenvalues at one third and at two thirds of every such line. Two lines
     with the same two sets of eigenvalues are one line for the crystal, two with other eigenvalues are not.
  4. Complete: every kind of line found in 3 must be a line of the path of the crystal.
     Not more than needed: no added line may have the eigenvalues of another line of the path.

Crystals: cubic P, F and B with the point groups Th and T (no fourfold axes), rhombohedral with -3, hexagonal
with -3, -3m1, -31m and 6/m, tetragonal P and B with 4/m, an orthorhombic crystal in a cell with two equal lengths, and
crystals with the symmetry of their lattice (nothing may be added, and nothing must be missing).

JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import itertools, math, os, shutil, sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Fr
import compare_bands as cb
ds = cb.ds

work, new, sh = cb.work, cb.new, cb.sh

def orbit(seed, generators, centring=()):
    """The positions that the operations make of one, without those a centring translation gives."""
    found, at = [tuple(Fr(x).limit_denominator(10000) for x in seed)], 0
    def known(p):
        for q in found:
            for t in ((0, 0, 0),) + tuple(centring):
                if all((a - b - Fr(s)) % 1 == 0 for a, b, s in zip(p, q, t)): return True
        return False
    while at < len(found):
        for g in generators:
            p = tuple(x % 1 for x in g(*found[at]))
            if not known(p): found.append(p)
        at += 1
    return [tuple(float(x) for x in p) for p in found]

H = Fr(1, 2)
three = lambda x, y, z: (z, x, y)
two_z = lambda x, y, z: (-x, -y, z)
two_x = lambda x, y, z: (x, -y, -z)
inv = lambda x, y, z: (-x, -y, -z)
four = lambda x, y, z: (-y, x, z)
hex3 = lambda x, y, z: (-y, x - y, z)
FACE, BODY = ((0, H, H), (H, 0, H), (H, H, 0)), ((H, H, H),)
al = lambda positions: [("Al", 13, 2.0, 1e-4, positions)]
T, TH = [three, two_z, two_x], [three, two_z, two_x, inv]
CUBE = (90, 90, 90)
CRYSTALS = {
    # lower than the lattice
    "p_th": ("P", (13.5, 13.5, 13.5) + CUBE, al(orbit((0, .21, .34), TH))),
    "p_t": ("P", (13.5, 13.5, 13.5) + CUBE, al(orbit((.12, .23, .38), T))),
    "f_th": ("F", (17.0, 17.0, 17.0) + CUBE, al(orbit((0, .13, .21), TH, FACE))),
    "b_th": ("B", (14.0, 14.0, 14.0) + CUBE, al(orbit((0, .17, .29), TH, BODY))),
    "r_3": ("R", (13.0, 13.0, 15.0, 90, 90, 120), al(orbit((.08, .30, .58), [three, inv]))),
    "h_3": ("H", (10.0, 10.0, 8.0, 90, 90, 120), al(orbit((.15, .38, .27), [hex3, inv]))),
    "h_3m1": ("H", (14.0, 14.0, 10.0, 90, 90, 120), al(orbit((.32, .32, .27), [hex3, inv, lambda x, y, z: (x - y, -y, -z)]))),
    "h_31m": ("H", (14.0, 14.0, 10.0, 90, 90, 120), al(orbit((.2, .44, .27), [hex3, inv, lambda x, y, z: (-y, -x, -z)]))),
    "h_6m": ("H", (14.0, 14.0, 6.0, 90, 90, 120), al(orbit((.35, .12, 0), [lambda x, y, z: (x - y, x, z), inv]))),
    "t_4m": ("P", (11.0, 11.0, 9.0) + CUBE, al(orbit((.14, .31, .27), [four, inv]))),
    "bt_4m": ("B", (15.5, 15.5, 12.0) + CUBE, al(orbit((.13, .29, .2), [four, inv], BODY))),
    "o_in_t": ("P", (7.6, 7.6, 6.0) + CUBE, [("Al", 13, 2.0, 1e-4, [(0, 0, 0)]), ("Si", 14, 1.7, 1e-4, [(.5, 0, 0)])]),
    # with the symmetry of the lattice
    "cscl": ds.CRYSTALS["cscl"], "rutile": ds.CRYSTALS["rutile"], "nacl": ds.CRYSTALS["nacl"], "fe_bcc": ds.CRYSTALS["fe_bcc"],
    "mg_hcp": ds.CRYSTALS["mg_hcp"], "bi_a7": ds.CRYSTALS["bi_a7"],
}
# whether lines must be added (None: either is right, the eigenvalues decide)
EXPECTED = dict(p_th=True, p_t=True, o_in_t=True, cscl=False, rutile=False, nacl=False, fe_bcc=False, mg_hcp=False, bi_a7=False,
                t_4m=False, h_3=True, h_6m=False)

def basis(lattice, cell):
    """The Cartesian vectors of the three units of case.klist, as rows (lengths in 1/bohr over 2 pi)."""
    a, b, c = cell[:3]
    if lattice == "H":
        return [(2 / math.sqrt(3) / a, 0, 0), (1 / math.sqrt(3) / a, 1 / a, 0), (0, 0, 1 / c)]
    if lattice == "R":
        s = 1 / math.sqrt(3) / a
        return [(s, -1 / a, 1 / c), (s, 1 / a, 1 / c), (-2 * s, 0, 1 / c)]
    return [(1 / a, 0, 0), (0, 1 / b, 0), (0, 0, 1 / c)]

def of_lattice(rows):
    """Matrices of -1, 0, 1 on the columns of k that keep the lengths and angles."""
    metric = [[sum(x * y for x, y in zip(rows[i], rows[j])) for j in range(3)] for i in range(3)]
    size = max(abs(x) for r in metric for x in r)
    out = []
    for e in itertools.product((-1, 0, 1), repeat=9):
        m = [e[0:3], e[3:6], e[6:9]]
        if all(abs(sum(m[p][i] * metric[p][q] * m[q][j] for p in range(3) for q in range(3)) - metric[i][j]) < 1e-6 * size
               for i in range(3) for j in range(3)):
            out.append(m)
    return out

def corners(klist):
    """The lines of a case.klist_band with at least one k-point between two named ones: (name, k), (name, k)."""
    rows = [l for l in klist.splitlines() if l.strip() and not l.startswith("END")]
    # corners are simple fractions or multiples of 1/1000; where the columns cannot hold one, the file has the
    # nearest they can
    def exact(n, d):
        x = Fr(n, d)
        return x if x.denominator <= 1000 else Fr(round(1000 * x), 1000)
    named = [(i, l[:10].strip(), tuple(exact(int(l[10 + 5 * j:15 + 5 * j]), int(l[25:30])) for j in range(3)))
             for i, l in enumerate(rows) if l[:10].strip()]
    return [((n1, k1), (n2, k2)) for (i1, n1, k1), (i2, n2, k2) in zip(named, named[1:]) if i2 > i1 + 1]

def klist(points):
    out = []
    for k in points:
        d = math.lcm(*(x.denominator for x in k))
        out.append(f"{'':<10}{int(k[0] * d):5d}{int(k[1] * d):5d}{int(k[2] * d):5d}{d:5d}  2.0")
    out[0] += "-8.00 8.00"
    return "\n".join(out) + "\nEND\n"

def thirds(a, b):
    return tuple(tuple(x + t * (y - x) for x, y in zip(a, b)) for t in (Fr(1, 3), Fr(2, 3)))

def case(name):
    top = f"{work}/{name}"; d = f"{top}/c"; shutil.rmtree(top, ignore_errors=True); os.makedirs(d)
    open(f"{d}/c.struct", "w").write(ds.struct(name, *CRYSTALS[name]))
    code, out = sh("init_lapw -b -numk 100 -rkmax 5.5 > init.log 2>&1 && x lapw0 > lapw0.log 2>&1", d)
    if code or not os.path.exists(f"{d}/c.vsp"): return name, ["the original could not prepare the case"], {}
    complex_ = "-c" if os.path.exists(f"{d}/c.in1c") else ""
    text = open(f"{d}/c.struct").read().splitlines()
    lattice = text[1][:3].strip()
    cell = [float(text[3][10 * i:10 * i + 10]) for i in range(6)]
    code, out = sh(f"{new} kpath c -points 300 -lattice", d)
    if code: return name, [f"wienx kpath -lattice: {out.strip()[-200:]}"], {}
    usual = corners(open(f"{d}/c.klist_band").read())
    code, out = sh(f"{new} kpath c -points 300", d)
    if code: return name, [f"wienx kpath: {out.strip()[-200:]}"], {}
    whole = corners(open(f"{d}/c.klist_band").read())
    if whole[:len(usual)] != usual: return name, ["the path of the crystal does not begin with the path of the lattice"], {}
    added = whole[len(usual):]
    turn = lambda m, k: tuple(sum(m[r][c] * k[c] for c in range(3)) for r in range(3))
    matrices = of_lattice(basis(lattice, cell))
    # the two points of every line and of every image of a line of the lattice's path
    images = [[thirds(turn(m, a[1]), turn(m, b[1])) for m in matrices] for a, b in usual]
    own = [thirds(a[1], b[1]) for a, b in whole]
    points = sorted({p for line in images for pair in line for p in pair} | {p for pair in own for p in pair})
    open(f"{d}/c.klist_band", "w").write(klist(points))
    code, out = sh(f"{new} lapw1 c -band {complex_}", d, timeout=7200)
    if code: return name, [f"wienx lapw1: {out.strip()[-300:]}"], {}
    bands = cb.energies(f"{d}/c.energy")
    if len(bands) != len(points): return name, [f"{len(points)} k-points asked, {len(bands)} in case.energy"], {}
    low = min(len(b) for b in bands) - 2   # the highest bands of two k-points need not be the same ones
    energy = {p: b[:low] for p, b in zip(points, bands)}
    seen = dict(lattice=lattice, lines=len(usual), added=[f"{a[0]} - {b[0]}" for a, b in added], matrices=len(matrices), points=len(points),
                within=0.0, between=9.9)
    def off(p, q): return max(abs(x - y) for x, y in zip(energy[p], energy[q]))
    def same(x, y):
        """Whether two lines (pairs of points) have the same eigenvalues, in either direction."""
        d = min(max(off(x[0], y[0]), off(x[1], y[1])), max(off(x[0], y[1]), off(x[1], y[0])))
        if d < 1e-6: seen["within"] = max(seen["within"], d); return True
        if d > 1e-4: seen["between"] = min(seen["between"], d); return False
        raise ValueError(f"two lines differ by {d:.1e} Ry: neither the same nor different")
    bad = []
    try:
        kinds = 0
        for line, (a, b) in zip(images, usual):
            classes = []
            for pair in line:
                if not any(same(pair, c) for c in classes): classes.append(pair)
            kinds += len(classes)
            for c in classes:
                if not any(same(c, o) for o in own):
                    bad.append(f"an image of {a[0]} - {b[0]} is another line for the crystal and not on its path "
                               f"(at {' '.join(str(x) for x in c[0])})")
        seen["kinds"] = kinds
        for i in range(len(usual), len(whole)):
            for j in range(i):
                if same(own[i], own[j]):
                    bad.append(f"the added line {whole[i][0][0]} - {whole[i][1][0]} has the eigenvalues of {whole[j][0][0]} - {whole[j][1][0]}")
    except ValueError as e:
        bad.append(str(e))
    expected = EXPECTED.get(name)
    if expected is not None and expected != bool(added):
        bad.append("lines were added, none were expected" if added else "no line was added, some were expected")
    if not bad: shutil.rmtree(top, ignore_errors=True)
    return name, bad, seen

def main():
    if not os.path.exists(new): raise SystemExit(f"{new} is not built")
    names = [n for n in CRYSTALS if not os.environ.get("ONLY") or n in os.environ["ONLY"].split(",")]
    failed, lines, points, more = 0, 0, 0, 0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, seen in pool.map(case, names):
            failed += bool(bad)
            if seen:
                lines += seen["lines"]; points += seen["points"]; more += len(seen["added"])
                print(f"{name:8s} {'DIFFERENT' if bad else 'ok':9s} lattice {seen['lattice']:3s} {seen['lines']:2d} lines, {seen['matrices']:2d} operations of "
                      f"the lattice, {seen['points']:4d} k-points, {seen.get('kinds', '?')} kinds of lines; added: {', '.join(seen['added']) or 'none'}; "
                      f"same lines differ by at most {seen['within']:.1e} Ry, other lines by at least {seen['between']:.1e} Ry", flush=True)
            else: print(f"{name:8s} DIFFERENT", flush=True)
            for b in bad: print("    " + b, flush=True)
    print(f"\n{len(names)} crystals, {failed} with differences; {lines} lines of the usual paths, {more} lines added, {points} k-points computed")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
