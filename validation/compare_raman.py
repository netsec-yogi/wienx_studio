#!/usr/bin/env python3
"""Raman activities: the derivative of the dielectric tensor of the electrons by the position of an atom, and
what `wienx calculate -phonons ... -raman` makes of it.

usage: compare_raman.py WORKDIR [si] [flow] [zno]

Phonopy must be installed for `flow` and `zno` (WIENX_PHONOPY_PYTHON, or where `wienx phonopy` finds it).
No program of WIEN2k makes Raman activities; what is compared with WIEN2k 24.1 is the quantity they are made of.

si    silicon, the cell of two atoms (lattice F) with one atom moved by 0.01 angstrom along z; the dielectric
      tensor gets an element xy that the crystal at rest does not have:
      (a) WIEN2k 24.1: `init_lapw -b -numk 1000`, `run_lapw`, then `lapw1` up to 3 Ry above the Fermi energy,
          `lapw2 -fermi`, `optic` with all six columns, `joint`, `kram` with the broadening 0.1 eV;
      (b) WienX on the same struct file with its own cycle, `wienx optics -numk 1000 -de 3`: the real part of
          xx and xy at the lowest energy against (a);
      (c) the convergence with the k-points of `wienx epsilon`, directly and with `-finer`, and the Raman
          polarizability of silicon `Ω dχ_xy/du_z` that follows (measured: 23 ± 4 angstrom², see
          SCIENTIFIC_VALIDATION.md).
flow  silicon, `wienx calculate -phonons 1,1,1 -raman 512 -raman-de 3 -raman-finer 5` in the cell of eight atoms:
      the mode T2g alone is active; its three Raman tensors have the elements xy, xz, yz only, equally; the
      activity is `126 d²/M` with the derivative `d` of the result (written out here: three modes with one pair
      of off-diagonal elements `d sqrt(2/M)` each); `d` against (c) of `si`, which is another cell, another
      symmetry and no Phonopy. Needs the part si in WORKDIR.
zno   wurtzite ZnO (lattice H, polar), `-phonons 1,1,1 -born 4,4,3 -raman 300 -raman-de 3 -raman-finer 3`: the
      two modes B1, which symmetry forbids, have no activity; A1 has xx = yy and zz only, E1 xz and yz only, E2
      xx = yy = xy only (the squares summed over the two modes of a line); the derivatives of the four atoms add
      up to nothing; the Born charges are those of the calculation without -raman (compare_berry.py zno).
      Not part of the default run (an hour).
"""
import json, math, os, pathlib, re, shutil, subprocess, sys

here = pathlib.Path(__file__).resolve().parent
wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(sys.argv[1]).resolve()
parts = sys.argv[2:] or ["si", "flow"]
env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "4"))
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat")
BOHR = 0.529177210903
A = 10.2625  # bohr, as validation/golden/phonons_si/si.struct
MOVED = 0.01  # angstrom
MASS = 28.0855
failed = []

_berry = (here / "compare_berry.py").read_text()
ZNO = re.search(r'^ZNO = """(.*?)"""', _berry, re.S | re.M).group(1)


def run(d, *cmd, original=False, threads=None):
    if original:
        e = dict(ref, OMP_NUM_THREADS=threads) if threads else ref
        out = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(cmd)], cwd=d, env=e, capture_output=True, text=True)
    else:
        out = subprocess.run([str(wienx), *cmd], cwd=d, env=env, capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit(f"{'x ' if original else 'wienx '}{' '.join(cmd)} in {d}:\n{out.stdout[-2000:]}\n{out.stderr[-2000:]}")
    return out


def report(ok, text):
    print(("ok      " if ok else "DIFFERS ") + text, flush=True)
    if not ok: failed.append(text)


def moved_cell():
    """Silicon, lattice F, the two atoms on their own, the first moved along z."""
    atom = lambda n, x, y, z: (f"ATOM{-n:4d}: X={x:.8f} Y={y:.8f} Z={z:.8f}\n          MULT= 1          ISPLIT= 8\n"
                               f"Si{n}        NPT=  781  R0=0.00010000 RMT=    2.1000   Z: 14.0                   \n"
                               "LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000\n                     0.0000000 1.0000000 0.0000000\n"
                               "                     0.0000000 0.0000000 1.0000000\n")
    return ("Si diamond, atom 1 moved along z\nF   LATTICE,NONEQUIV.ATOMS:  2\nMODE OF CALC=RELA unit=bohr\n"
            f" {A:9.6f} {A:9.6f} {A:9.6f} 90.000000 90.000000 90.000000\n"
            + atom(1, 0.125, 0.125, 0.125 + MOVED / (A * BOHR)) + atom(2, 0.875, 0.875, 0.875) + "   0      NUMBER OF SYMMETRY OPERATIONS\n")


def tensor_of(text):
    rows = re.search(r"dielectric tensor.*?:\n((?:\s+-?[0-9.]+\s+-?[0-9.]+\s+-?[0-9.]+\n){3})", text, re.S).group(1)
    return [[float(x) for x in row.split()] for row in rows.strip().split("\n")]


def polarizability(xy):
    """Ω dχ_xy/du_z of the cell of two atoms, angstrom², from the element xy that the displacement made."""
    return (A * BOHR) ** 3 / 4 / (4 * math.pi) * xy / MOVED


def si():
    above = 3.0
    # (a) WIEN2k 24.1
    o = work / "si" / "original" / "case"
    if not (o / "case.epsilon").exists() or (o / "case.epsilon").stat().st_size == 0:
        shutil.rmtree(o, ignore_errors=True); o.mkdir(parents=True)
        (o / "case.struct").write_text(moved_cell())
        run(o, "init_lapw", "-b", "-numk", "1000", original=True)
        for _ in range(20):
            if "Normalization of interstitial" in (o / "case.outputd").read_text(errors="replace"): break
            run(o, "x", "dstart", original=True)
        run(o, "run_lapw", "-ec", "0.000001", "-cc", "0.0001", original=True)
        # without inversion the case is a complex one
        c = ["-c"] if (o / "case.in1c").exists() and (o / "case.in1c").stat().st_size > 0 else []
        in1 = o / ("case.in1c" if c else "case.in1")
        lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in in1.read_text().splitlines()]
        in1.write_text("\n".join(lines) + "\n")
        # (optic of the original prints these limits with three digits before the point, and joint reads them back)
        (o / "case.inop").write_text("99999 1\n-5.0 5.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
        (o / "case.injoint").write_text("    1  9999 9999\n   0.0000    0.00100   5.0000\neV\n     4\n     6\n")
        (o / "case.inkram").write_text("  0.1\n  0.0\n  0\n")
        for step in (["lapw1", *c], ["lapw2", *c, "-fermi"], ["optic", *c], ["joint"], ["kram"]):
            run(o, "x", *step, original=True, threads="1")
    first = [float(x) for x in next(line for line in (o / "case.epsilon").read_text().splitlines() if line.strip() and not line.startswith("#")).split()]
    theirs = {"energy": first[0], "xx": first[1], "zz": first[5], "xy": first[7]}
    # (b) WienX, its own cycle
    d = work / "si" / "wienx" / "case"
    if not (d / "case.scf").exists():
        shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
        (d / "case.struct").write_text(moved_cell())
        run(d, "calculate", "case", "-init", "-numk", "1000", "-scf", "-ec", "0.000001", "-cc", "0.0001")
    run(d, "optics", "case", "-numk", "1000", "-de", str(above))
    found = json.loads((d / "case.optics.json").read_text())
    ours = {"energy": found["energies_ev"][0]}
    for component in found["components"]:
        for member in component["members"]:
            ours[member] = component["epsilon_re"][0]
    report(abs(ours["energy"] - theirs["energy"]) < 2e-5 and abs(ours["xx"] - theirs["xx"]) < 2e-3 * theirs["xx"] and abs(ours["zz"] - theirs["zz"]) < 2e-3 * theirs["zz"]
           and abs(ours["xy"] - theirs["xy"]) < 5e-3 * abs(theirs["xy"]),
           f"si (a, b): one atom of two moved by {MOVED} angstrom along z, 1000 k-points, states up to {above} Ry, broadening 0.1 eV, at {theirs['energy']:.4f} eV: "
           f"WIEN2k 24.1 (cycle, lapw1, lapw2 -fermi, optic, joint, kram) Re eps xx {theirs['xx']:.5f}, zz {theirs['zz']:.5f}, xy {theirs['xy']:.5f}; "
           f"WienX (its own cycle, wienx optics) {ours['xx']:.5f}, {ours['zz']:.5f}, {ours['xy']:.5f}: the element that the displacement makes agrees within "
           f"{abs(ours['xy'] - theirs['xy']) / abs(theirs['xy']):.1e}")
    # (c) convergence
    rows = []
    for label, options in [("1000", ["-k", "1000"]), ("8000", ["-k", "8000"]), ("27000", ["-k", "27000"]), ("64000", ["-k", "64000"]), ("1000, 3 times finer by k.p", ["-k", "1000", "-finer", "3"]),
                           ("1000, 5 times finer", ["-k", "1000", "-finer", "5"]), ("8000, 3 times finer", ["-k", "8000", "-finer", "3"])]:
        t = tensor_of(run(d, "epsilon", "case", *options, "-de", str(above)).stdout)
        rows.append((label, t[0][0], t[0][1]))
    (work / "si" / "converged.json").write_text(json.dumps({"xy": rows[-1][2], "polarizability": polarizability(rows[-1][2])}))
    best = polarizability(rows[-1][2])
    direct, by_kp, finest = polarizability(rows[2][2]), polarizability(rows[4][2]), polarizability(rows[3][2])
    # k.p between the k-points is an approximation: the element that a displacement makes takes it less well (4 per cent
    # from 1000 k-points) than the tensor itself (5e-4, compare_optic.py check (l))
    report(abs(by_kp - direct) < 0.05 * direct and abs(best - finest) < 0.05 * finest and abs(polarizability(rows[5][2]) - best) < 0.03 * best,
           "si (c): wienx epsilon, element xy and the Raman polarizability Ω dχ_xy/du_z it stands for: "
           + "; ".join(f"{label} k-points {xy:.5f} ({polarizability(xy):.2f} angstrom²)" for label, _, xy in rows)
           + f". 27000 k-points directly and 1000 with -finer 3 are the same mesh: {abs(by_kp - direct) / direct:.1e} apart; "
           f"the finest by k.p and the finest directly: {abs(best - finest) / finest:.1e} apart. Measured 23 ± 4 angstrom²")


def phonopy_there():
    out = subprocess.run([str(wienx), "phonopy"], env=env, capture_output=True, text=True)
    return out.returncode == 0 and '"available":true' in out.stdout.replace(" ", "")


def flow():
    d = work / "flow" / "case"
    if not (d / "case.phonons.json").exists():
        shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
        shutil.copy(here / "golden/phonons_si/si.struct", d / "case.struct")
        run(d, "calculate", "case", "-events", "../events.jsonl", "-phonons", "1,1,1", "-raman", "512", "-raman-de", "3", "-raman-finer", "5")
    result = json.loads((d / "case.phonons.json").read_text())
    made, gamma = result["raman"], result["gamma"]
    lines = [line for line in gamma["raman"]["lines"] if not line["acoustic"]]
    sets = {tuple(s["modes"]): s for s in gamma["sets"]}
    report(result["intensities"]["raman"] and len(lines) == 1 and sets[tuple(lines[0]["modes"])]["label"] == "T2g" and sets[tuple(lines[0]["modes"])]["raman"],
           f"flow: silicon, {made['cells']} displaced cells of eight atoms: one line at {lines[0]['frequency']:.3f} THz, the three modes T2g, which symmetry allows")
    squares = lines[0]["squares"]
    off = [squares[0][1], squares[0][2], squares[1][2]]
    report(max(squares[i][i] for i in range(3)) < 1e-8 * off[0] and max(off) - min(off) < 1e-8 * off[0] and abs(lines[0]["depolarization"] - 0.75) < 1e-9,
           f"flow: the squares of the Raman tensors of the three modes: xx, yy, zz {max(squares[i][i] for i in range(3)):.1e}, xy, xz, yz {off[0]:.4f} each "
           f"(angstrom⁴/amu); depolarization ratio {lines[0]['depolarization']:.4f} (3/4 for a tensor without a mean)")
    d_of = sorted({round(abs(x), 6) for atom in made["atoms"] for m in atom["derivative"] for row in m for x in row if abs(x) > 1e-6})
    signs = sum(atom["derivative"][0][1][2] for atom in made["atoms"])
    derivative = abs(made["atoms"][0]["derivative"][0][1][2])
    identity = 126 * derivative ** 2 / MASS
    report(len(d_of) == 1 and abs(signs) < 1e-9 * derivative and made["sum_rule"]["largest"] < 1e-9 * derivative and abs(lines[0]["activity"] - identity) < 1e-6 * identity,
           f"flow: the derivative of the polarizability by the position of an atom has one number, {derivative:.3f} angstrom² (in xy for z and its permutations), with one sign on one "
           f"sublattice and the other on the other (sum over the atoms {made['sum_rule']['largest']:.1e}); activity {lines[0]['activity']:.3f} angstrom⁴/amu against 126 d²/M = {identity:.3f}")
    converged = work / "si" / "converged.json"
    if converged.exists():
        other = json.loads(converged.read_text())["polarizability"]
        mesh = made["transitions_mesh"]
        # two cells, two kinds of mesh, neither converged to better than a few per cent (part si (c)), and k.p in both
        report(abs(derivative - other) < 0.10 * other,
               f"flow: that derivative, {derivative:.2f} angstrom² ({made['kpoints']} k-points of the cell of eight atoms, {mesh['kpoints']} by k.p, the bands of k.p within "
               f"{mesh['rms_difference_at_neighbours_ry'] * 1000:.2f} mRy of the neighbouring k-points), against {other:.2f} from the cell of two atoms with one atom moved along z "
               f"(part si, 8000 k-points and 216000 by k.p): {abs(derivative - other) / other:.1e} apart")
    else:
        report(False, "flow: the part si has to run first in this WORKDIR")
    # the same number by hand from the tensors of the two displaced cells, which the events carry
    cells = {}
    for line in (d.parent / "events.jsonl").read_text().splitlines():
        e = json.loads(line)
        if e.get("event") == "displacement" and e.get("kind") == "raman":
            cells.setdefault(e["number"], {}).update({k: e[k] for k in ("vector_angstrom", "dielectric") if e.get(k) is not None})
    forth, back = [cells[n] for n in sorted(cells)]
    u = forth["vector_angstrom"]
    c = max(range(3), key=lambda i: abs(u[i]))
    a, b = [i for i in range(3) if i != c]
    by_hand = abs(forth["dielectric"]["tensor"][a][b] - back["dielectric"]["tensor"][a][b]) / (2 * abs(u[c])) * made["volume_angstrom3"] / (4 * math.pi)
    even = abs(forth["dielectric"]["tensor"][a][b] + back["dielectric"]["tensor"][a][b]) / 2
    report(sorted(abs(x) for x in u)[1] < 1e-12 and [-x for x in u] == back["vector_angstrom"] and abs(by_hand - derivative) < 1e-9 * derivative,
           f"flow: by hand from the two tensors of the events (atom moved by {u} and back, element {'xyz'[a]}{'xyz'[b]}: {forth['dielectric']['tensor'][a][b]:.6f} and "
           f"{back['dielectric']['tensor'][a][b]:.6f}), (Ω/4π) Δε/2u = {by_hand:.6f} angstrom², the derivative of the result {derivative:.6f}. Half the sum of the two, {even:.4f}, "
           "is what the tetrahedra of a mesh with the symmetry of the displaced cell leave in an element that vanishes in the crystal; the difference forth and back takes it off")
    # an earlier run is taken up: nothing is calculated again
    before = (d.parent / "events.jsonl").read_text().count('"state":"started"')
    run(d, "calculate", "case", "-events", "../events.jsonl", "-continue", "-phonons", "1,1,1", "-raman", "512", "-raman-de", "3", "-raman-finer", "5")
    after = (d.parent / "events.jsonl").read_text().count('"state":"started"')
    again = json.loads((d / "case.phonons.json").read_text())
    same = all(p["modes"] == q["modes"] and abs(p["activity"] - q["activity"]) <= 1e-9 * abs(q["activity"])
               for p, q in zip(again["gamma"]["raman"]["lines"], gamma["raman"]["lines"]) if not q["acoustic"])
    report(before == after and same,
           f"flow: -continue on the finished calculation starts no displaced cell again ({before} before, {after} after) and gives the same activities")


def zno():
    d = work / "zno" / "case"
    if not (d / "case.phonons.json").exists():
        shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
        (d / "case.struct").write_text(ZNO)
        run(d, "calculate", "case", "-events", "../events.jsonl", "-phonons", "1,1,1", "-born", "4,4,3", "-raman", "300", "-raman-de", "3", "-raman-finer", "3")
    result = json.loads((d / "case.phonons.json").read_text())
    made, gamma = result["raman"], result["gamma"]
    sets = {tuple(s["modes"]): s for s in gamma["sets"]}
    lines = [line for line in gamma["raman"]["lines"] if not line["acoustic"]]
    largest = max(line["activity"] for line in lines)
    said, ok = [], True
    for line in lines:
        label = sets.get(tuple(line["modes"]), {}).get("label") or "?"
        s = line["squares"]
        diagonal, off = [s[0][0], s[1][1], s[2][2]], [s[0][1], s[0][2], s[1][2]]
        small = 1e-4 * largest
        if label.startswith("B"):
            fits = line["activity"] < small
        elif label.startswith("A1"):
            fits = abs(diagonal[0] - diagonal[1]) < 1e-3 * max(diagonal) + small and max(off) < small and line["activity"] > small
        elif label.startswith("E1"):
            fits = max(diagonal) < small and off[0] < small and abs(off[1] - off[2]) < 1e-3 * max(off) + small and line["activity"] > small
        elif label.startswith("E2"):
            fits = diagonal[2] < small and max(off[1:]) < small and abs(diagonal[0] - diagonal[1]) < 1e-3 * diagonal[0] + small and abs(diagonal[0] - off[0]) < 1e-3 * diagonal[0] + small
        else:
            fits = False
        ok = ok and fits
        said.append(f"{label} at {line['frequency']:.2f} THz: activity {line['activity']:.3f}, squares xx {diagonal[0]:.4f}, yy {diagonal[1]:.4f}, zz {diagonal[2]:.4f}, xy {off[0]:.4f}, "
                    f"xz {off[1]:.4f}, yz {off[2]:.4f}{'' if fits else ' (NOT the shape of its representation)'}")
    report(ok and len(lines) == 6, f"zno: {made['cells']} displaced cells, {made['kpoints']} k-points and {made['transitions_mesh']['kpoints']} by k.p; " + "; ".join(said))
    # a translation changes nothing: what is left measures the k-points and k.p (300 k-points, 3 times finer), and is taken off
    report(made["sum_rule"]["largest"] < 0.05 * made["sum_rule"]["largest_derivative"],
           f"zno: the mean of the derivatives of the four atoms, zero for a translation, is {made['sum_rule']['largest']:.4f} angstrom² at most, the largest derivative being "
           f"{made['sum_rule']['largest_derivative']:.3f} ({made['sum_rule']['largest'] / made['sum_rule']['largest_derivative']:.1%})")
    charges = result["born_charges"]["atoms"]
    report(abs(charges[0]["charge"][0][0] - 2.122) < 0.01 and abs(charges[0]["charge"][2][2] - 2.176) < 0.01 and result["intensities"]["infrared"],
           f"zno: together with -born: Z*(Zn) = {charges[0]['charge'][0][0]:.4f} across and {charges[0]['charge'][2][2]:.4f} along the axis, as without -raman (2.122 and 2.176)")


for part in parts:
    if part in ("flow", "zno") and not phonopy_there():
        sys.exit("Phonopy is not found (wienx phonopy)")
    {"si": si, "flow": flow, "zno": zno}[part]()
print("all agree" if not failed else f"{len(failed)} DIFFER")
sys.exit(1 if failed else 0)
