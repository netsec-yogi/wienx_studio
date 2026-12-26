#!/usr/bin/env python3
"""Compare the usual paths of `wienx kpath` with those of the Atomic Simulation Environment (ASE), which holds
the tables of Setyawan and Curtarolo (2010) as well and finds the standard cell of a lattice by itself.

usage: compare_kpath.py WORKDIR [SEED]        (needs the Python packages ase and numpy; they are no part of WienX)

First of all every corner of WienX must lie in the first Brillouin zone of its lattice, which needs no table.

For struct files of every lattice whose path follows the cell (B and F tetragonal and orthorhombic, the three
C lattices, R, P and CXZ with an oblique angle) with cells drawn at random, and for those of the fixed tables
(cubic, hexagonal, simple tetragonal):
  - the names of the corners in their order must be those of the path of ASE for the same lattice;
  - every line of the path must be the line of ASE (for a centred monoclinic lattice: of the table of ASE for
    one of the two or four cells for which that table puts its corners in the first Brillouin zone; the cell
    that ASE finds by itself is often none of them, and often it finds none): one operation of the point group of the lattice, with a
    vector of the reciprocal lattice, must bring the two ends and two points between them onto those of ASE.
The k-points are turned into Cartesian vectors as lapw1 of WIEN2k does it (conventional reciprocal vectors
for F, B and the C lattices with right angles, primitive ones for R, P and CXZ with an oblique angle).
Corners are rounded to 1/1000 of a reciprocal vector by WienX, hence the tolerance of 2/1000.

The simple orthorhombic path of WienX is named by the axes of the struct file and the triclinic one by the
cell as it is, both on purpose: they are not compared by name; for the triclinic cell every corner must be a
point that is its own inverse.
"""
import itertools, os, random, re, subprocess, sys
import numpy as np
from ase.cell import Cell
import ase.lattice
from ase.lattice import MCLC

EPS = 2e-6
# ASE refuses a monoclinic cell with b > c; the tables hold for such cells too (see standard_mclc)
ase.lattice.check_mcl = lambda *a: None

here = os.path.dirname(os.path.abspath(__file__))
new = os.environ.get("WIENX", f"{here}/../target/release/wienx")
work = sys.argv[1]
random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
os.makedirs(work, exist_ok=True)


def cells(lattice, a, b, c, al, be, ga):
    """Conventional and primitive cell (rows) and the reciprocal vectors of the units of case.klist."""
    conv = Cell.fromcellpar([a, b, c, al, be, ga]).array
    A, B, C = conv
    if lattice == "F":
        prim = np.array([(B + C) / 2, (A + C) / 2, (A + B) / 2])
    elif lattice == "B":
        prim = np.array([(-A + B + C) / 2, (A - B + C) / 2, (A + B - C) / 2])
    elif lattice == "CXY":
        prim = np.array([(A - B) / 2, (A + B) / 2, C])
    elif lattice == "CYZ":
        prim = np.array([A, (B - C) / 2, (B + C) / 2])
    elif lattice == "CXZ":
        prim = np.array([(A - C) / 2, B, (A + C) / 2])
    elif lattice == "R":
        s = 1 / np.sqrt(3)
        rec = np.array([[s / a, -1 / a, 1 / c], [s / a, 1 / a, 1 / c], [-2 * s / a, 0, 1 / c]])
        prim = np.linalg.inv(rec).T
    else:
        prim = conv
    primitive_units = lattice in ("R", "P", "H") or (lattice == "CXZ" and abs(ga - 90) > 1e-6)
    units = np.linalg.inv(prim).T if primitive_units else np.linalg.inv(conv).T
    return prim, units


def point_group(prim):
    n = np.array(list(itertools.product(range(-3, 4), repeat=3)))
    vectors = n @ prim
    lengths = np.linalg.norm(vectors, axis=1)
    images = [vectors[np.abs(lengths - np.linalg.norm(v)) < 1e-6] for v in prim]
    gram = prim @ prim.T
    ops = []
    for x in images[0]:
        for y in images[1]:
            if abs(x @ y - gram[0, 1]) > 1e-6:
                continue
            for z in images[2]:
                if abs(x @ z - gram[0, 2]) > 1e-6 or abs(y @ z - gram[1, 2]) > 1e-6:
                    continue
                ops.append(np.linalg.solve(prim, np.array([x, y, z])).T)
    return ops


def corners(lattice, par, name):
    d = f"{work}/{name}"
    os.makedirs(d, exist_ok=True)
    with open(f"{d}/{name}.struct", "w") as f:
        f.write("title\n%-4sLATTICE,NONEQUIV.ATOMS:  1\nMODE OF CALC=RELA unit=bohr\n" % lattice)
        f.write("".join("%10.6f" % x for x in par) + "\n")
    r = subprocess.run([new, "kpath", name, "-points", "60"], cwd=d, capture_output=True, text=True)
    if r.returncode:
        return r.stderr.strip()
    out = []
    for line in open(f"{d}/{name}.klist_band"):
        if line.startswith("END"):
            break
        if line[:10].strip():
            k = [int(line[10 + 5 * i:15 + 5 * i]) for i in range(4)]
            out.append((line[:10].strip(), np.array(k[:3]) / k[3]))
    return out


def compare(lattice, par, name):
    prim, units = cells(lattice, *par)
    got = corners(lattice, par, name)
    if isinstance(got, str):
        return "REFUSED " + got
    cell = Cell(prim)
    rename = {"GAMMA": "G", "SIGMA": "S", "SIGMA1": "S1"}
    ours = [rename.get(n, n) for n, _ in got]
    rec = cell.reciprocal()
    # every corner of WienX in the first Brillouin zone: no point of the reciprocal lattice nearer than the origin
    n = np.array([x for x in itertools.product(range(-4, 5), repeat=3) if any(x)]) @ rec
    for name, k in got:
        k = k @ units
        if (np.linalg.norm(k - n, axis=1) - np.linalg.norm(k)).min() < -2e-3 * np.linalg.norm(rec, axis=1).max():
            return f"OUTSIDE the corner {name} is not in the first Brillouin zone"
    lat = cell.get_bravais_lattice(eps=EPS)
    if lattice == "CXZ" and abs(par[5] - 90) > 1e-6:
        # ASE finds no standard cell for many of these lattices, or one for which its table puts corners
        # outside the first Brillouin zone; and the lattice has two or four standard cells, which differ in
        # the names of corners of the same kind: the path of WienX must be that of one of them
        candidates = []
        path = None if lat.variant.startswith("TRI") else cell.bandpath(npoints=0, eps=EPS)
        note = " (ASE: no cell)" if path is None else " (ASE: corners outside the zone)"
        if path is not None and in_zone(path.special_points, path.path, rec):
            candidates.append((lat.variant, path.path, {k: v @ rec for k, v in path.special_points.items()}))
            note = " (ASE: another standard cell)"
        candidates += [(v + note, t, sp) for v, t, sp in standard_mclc(prim, par)]
    else:
        path = cell.bandpath(npoints=0, eps=EPS)
        if lat.variant == "ORCF3" and len(ours) != 13:
            # ASE calls the lattice ORCF3 within 2e-4 of 1/a^2 = 1/b^2 + 1/c^2, WienX within 1e-6 of it
            return "ORCF3 for ASE, which is less strict: not compared"
        if not in_zone(path.special_points, path.path, rec):
            return f"{lat.variant}: ASE puts corners outside the first Brillouin zone"
        candidates = [(lat.variant, path.path, {k: v @ rec for k, v in path.special_points.items()})]
    ops = point_group(prim)

    def off(mine, ase, turn=True):
        best = 9.0
        for op in ops if turn else [np.eye(3)]:
            worst = 0.0
            for m, a in zip(mine, ase):
                f = (op @ m - a) @ prim.T
                worst = max(worst, np.abs(f - np.round(f)).max())
            best = min(best, worst)
        return best

    result = "no standard cell found"
    for variant, theirs, special in candidates:
        result = lines(variant, theirs, special, ours, got, units, off)
        if ": ok" in result or "not compared" in result:
            break
    return result


def lines(variant, theirs, special, ours, got, units, off):
    if variant in ("TET", "CUB", "ORC", "FCC", "BCC", "HEX"):
        # the path of the templates of WIEN2k, or of WienX by the axes of the struct file: the corners alone
        worst = max(off([k @ units], [special[n]]) for n, (_, k) in zip(ours, got))
        return f"{variant}: {'ok' if worst < 2e-3 else 'CORNERS'} (corners alone, off by {worst:.5f})"
    # the names of ASE in their order, a comma where the path jumps
    names, jumps, i = [], set(), 0
    while i < len(theirs):
        if theirs[i] == ",":
            jumps.add(len(names))
            i += 1
            continue
        j = i + 1
        while j < len(theirs) and theirs[j].isdigit():
            j += 1
        name = theirs[i:j]
        i = j
        # WienX rounds its corners to 1/1000: corners nearer to each other than that are one for it
        fresh = len(names) in jumps or not names
        if not fresh and off([special[names[-1]]], [special[name]], turn=False) < 1e-3:
            continue
        names.append(name)
    # a piece of one corner is none
    ends = sorted(jumps | {0, len(names)})
    for lo, hi in reversed(list(zip(ends, ends[1:]))):
        if hi - lo < 2:
            del names[lo:hi]
            jumps = {x - (hi - lo) if x >= hi else x for x in jumps}
    if ours != names:
        return f"{variant}: NAMES {' '.join(ours)} | ASE {theirs}"
    worst = 0.0
    for n in range(1, len(names)):
        if n in jumps:
            continue
        mine = [got[n - 1][1] @ units, got[n][1] @ units]
        ase = [special[names[n - 1]], special[names[n]]]
        ts = (0.0, 0.3, 0.7, 1.0)
        best = off([mine[0] * (1 - t) + mine[1] * t for t in ts], [ase[0] * (1 - t) + ase[1] * t for t in ts])
        worst = max(worst, best)
        if best > 2e-3:
            return f"{variant}: LINE {names[n - 1]}-{names[n]} is off by {best:.4f}"
    return f"{variant}: ok ({len(names)} corners, off by {worst:.5f})"


def in_zone(points, path, rec):
    """Whether the corners on a path (fractions of the reciprocal vectors rec) lie in the first zone."""
    n = np.array([x for x in itertools.product(range(-4, 5), repeat=3) if any(x)]) @ rec
    used = set(re.findall(r"[A-Z]\d?", path))
    for name, f in points.items():
        k = f @ rec
        if name in used and (np.linalg.norm(k - n, axis=1) - np.linalg.norm(k)).min() < -1e-7:
            return False
    return True


def standard_mclc(prim, par):
    """The standard cells of a centred monoclinic lattice, sought among the cells of its oblique plane: those
    for which the table of ASE puts every corner of the path in the first Brillouin zone. For each the
    special points of ASE, turned onto the lattice as it lies here."""
    found = []
    a, b, c, _, _, ga = par
    cos = np.cos(np.radians(ga))
    n = np.array(list(itertools.product(range(-4, 5), repeat=3)))
    vectors = n @ prim
    lengths = np.linalg.norm(vectors, axis=1)
    for m, nn, p, q in itertools.product(range(-3, 4), repeat=4):
        if abs(m * q - nn * p) != 1 or m % 2 == 0 or nn % 2 or m < 0:
            continue
        b2 = m * m * a * a + nn * nn * b * b + 2 * m * nn * a * b * cos
        c2 = p * p * a * a + q * q * b * b + 2 * p * q * a * b * cos
        bc = m * p * a * a + nn * q * b * b + (m * q + nn * p) * a * b * cos
        if bc <= 1e-9:
            continue
        lat = MCLC(c, np.sqrt(b2), np.sqrt(c2), np.degrees(np.arccos(bc / np.sqrt(b2 * c2))))
        std = lat.tocell().array
        rec = np.linalg.inv(std).T
        if not in_zone(lat.get_special_points(), lat.special_path, rec):
            continue
        turn = None
        images = [vectors[np.abs(lengths - np.linalg.norm(v)) < 1e-6] for v in std]
        gram = std @ std.T
        for x in images[0]:
            for y in images[1]:
                if abs(x @ y - gram[0, 1]) > 1e-6:
                    continue
                for z in images[2]:
                    if abs(x @ z - gram[0, 2]) > 1e-6 or abs(y @ z - gram[1, 2]) > 1e-6:
                        continue
                    if abs(abs(np.linalg.det(np.array([x, y, z]))) - abs(np.linalg.det(prim))) > 1e-6:
                        continue
                    turn = np.linalg.solve(std, np.array([x, y, z])).T
        if turn is not None:
            special = {k: turn @ (v @ rec) for k, v in lat.get_special_points().items()}
            found.append((lat.variant, lat.special_path, special))
    return found


def r(lo=5.0, hi=12.0):
    return round(random.uniform(lo, hi), 6)


cases = [("F", [7.5, 7.5, 7.5, 90, 90, 90]), ("B", [5.4, 5.4, 5.4, 90, 90, 90]), ("P", [6, 6, 6, 90, 90, 90]),
         ("P", [6, 6, 9, 90, 90, 90]), ("H", [5, 5, 8, 90, 90, 120])]
for _ in range(6):
    a, c = r(), r()
    cases += [("B", [a, a, c, 90, 90, 90]), ("B", [a, c, a, 90, 90, 90]), ("B", [c, a, a, 90, 90, 90])]
    cases += [("F", [a, a, c, 90, 90, 90]), ("F", [c, a, a, 90, 90, 90])]
    cases += [("CXY", [a, a, c, 90, 90, 90]), ("CYZ", [c, a, a, 90, 90, 90]), ("CXZ", [a, c, a, 90, 90, 90])]
    cases += [("R", [a, a, c, 90, 90, 120]), ("R", [a, a, round(a * random.uniform(0.6, 4.5), 6), 90, 90, 120])]
for _ in range(12):
    cases += [("B", [r(), r(), r(), 90, 90, 90]), ("F", [r(), r(), r(), 90, 90, 90])]
    cases += [(lat, [r(), r(), r(), 90, 90, 90]) for lat in ("CXY", "CXZ", "CYZ")]
for _ in range(30):
    g = round(random.uniform(50, 130), 4)
    cases += [("P", [r(), r(), r(), 90, 90, g]), ("P", [r(), r(), r(), 90, g, 90]), ("P", [r(), r(), r(), g, 90, 90])]
for _ in range(150):
    cases.append(("CXZ", [r(4, 14), r(4, 14), r(4, 14), 90, 90, round(random.uniform(40, 140), 4)]))
# the face-centred orthorhombic lattice between its two kinds: 1/a^2 = 1/b^2 + 1/c^2
b, c = 9.0, 12.0
cases.append(("F", [round((1 / b**2 + 1 / c**2) ** -0.5, 6), b, c, 90, 90, 90]))

# the centred monoclinic lattice between its kinds: the first two reciprocal vectors of the primitive cell at
# right angles (MCLC2), and b cos(alpha) / c + b^2 sin^2(alpha) / a^2 = 1 (MCLC4)
for u, v, g in ((7.0, 9.0, 70.0), (6.0, 11.0, 62.0), (8.0, 8.5, 75.0)):
    sin, cos = np.sin(np.radians(g)), np.cos(np.radians(g))
    cases.append(("CXZ", [u, v, round(u * sin, 6), 90, 90, g]))
    cases.append(("CXZ", [u, v, round(u * sin / np.sqrt(1 - u * cos / v), 6), 90, 90, g]))

count, bad = {}, 0
for n, (lattice, par) in enumerate(cases):
    try:
        result = compare(lattice, par, f"k{n}")
    except Exception as e:  # ASE refuses a cell between two kinds of a lattice
        result = f"ASE: {type(e).__name__} {e}"
    key = lattice + " " + (result.rsplit(": ok", 1)[0] if ": ok" in result else result.split(": ")[0]) + (" corners alone" if "corners alone" in result else "")
    ok = ": ok" in result or "not compared" in result
    count[(key, ok)] = count.get((key, ok), 0) + 1
    if not ok:
        bad += 1
        print(lattice, " ".join(f"{x:g}" for x in par), result)
for (key, ok), n in sorted(count.items()):
    print(f"{n:4d} {'agree' if ok else 'DIFFER'}  {key}")

# triclinic: every corner its own inverse
for n in range(5):
    got = corners("P", [r(), r(), r(), 70 + 5 * n, 95 + 3 * n, 60 + 9 * n], f"t{n}")
    assert not isinstance(got, str), got
    assert all(np.abs(2 * k - np.round(2 * k)).max() < 1e-9 for _, k in got) and len(got) == 11, got
print("triclinic: 5 cells, every corner is its own inverse")
sys.exit(1 if bad else 0)
