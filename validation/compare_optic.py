#!/usr/bin/env python3
"""Momentum matrix elements, the dielectric function and its static limit against optic, joint and kram.

    compare_optic.py WORKDIR [case...]

The reference installation (.reference/wienroot) needs optic, opticc, joint and kram beside WIEN2k 24.1
(.reference/build_reference.sh builds them). The reference programs run with one thread: the last digits of
case.symmat depend on the number of threads.

cases: gaas (lattice F, no inversion: complex), zno (lattice H, xx and zz differ), si (inversion: real), ni
(two spins, a metal: the tetrahedra that the Fermi surface cuts). For each the original cycle, then lapw1,
lapw2 -fermi, optic, joint, kram of the original with the templates (two columns, 0.1 eV broadening). Then:

  (a) `wienx optic -as-wien2k` on the files of the original: case.symmat and the complex elements of
      case.mommat2. That switch leaves out what optic of WIEN2k 24.1 leaves out (D-068). The elements of the
      original carry an error of up to 1e-5 at all k-points but the first (its table of the step function).
  (b) `wienx optic` as it is: how far its elements are from the original's, the imaginary parts of the diagonal
      elements of both (the momentum is Hermitian: they are zero), and how far the dielectric function moves.
  (c) `wienx joint` on case.symmat, case.weight and case.kgen of the original: case.joint.
  (d) `wienx kram` on case.joint of the original: every file it writes, and their heads.
  (e) joint of the original reading case.symmat of `wienx optic -as-wien2k`.
  (f) `wienx epsilon` (insulators): against the static limit from the chain optic, joint, kram of WienX without
      broadening on the same k-points and states; for the metal it has to refuse.
  (g) `wienx optics` (what the application plots): the curves of case.optics.json against the chain lapw1,
      lapw2 -fermi, optic, joint, kram of WienX on the same k-points and states with the same broadening, the two
      spins added as addjoint-updn_lapw adds them; and that the files of the k-mesh of the cycle are put back.
      case.joint agrees to the digits of case.symmat; the spectra to about 1e-4, because kram of the chain reads
      energies rounded to 1e-5 eV from case.joint, which a broadening of 0.1 eV turns into that much.
  (h) metals, `wienx joint` with switch 7 on case.mat_diag, case.weight and case.kgen of the original: the plasma
      frequency, the Drude curves of case.joint, and case.sigma_intra with `-as-wien2k` (in eV the conductivity
      of the original is too large by the square of the Rydberg in eV; without the switch WienX writes it right).
  (i) metals, `wienx kram -as-wien2k` with a Drude term on case.joint of the original: every file. With
      broadening kram of the original leaves the Drude term out of the absorption coefficient alone; without
      the switch WienX has it there too, and only that file differs.
  (j) metals, `wienx optics -drude`: the plasma frequency against `wienx joint` with switch 6 on the same mesh,
      spin by spin, the squares added; the dielectric function against `wienx kram` with that Drude term.
  (k) metals, `wienx optics -refine 3`: the plasma frequency and the Fermi energy on the finer mesh of k.p against
      kgen, lapw1, lapw2 -fermi, optic and joint with switch 6 on that mesh.
  (l) every case, `wienx optics -finer 3`: the dielectric function (and the static constant of an insulator) from
      the transitions on the finer mesh of k.p against kgen, lapw1, lapw2 -fermi, optic, joint and kram on that
      mesh, and against the sum on the k-points themselves, which it has to beat by a factor of two at least.
"""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys

here = pathlib.Path(__file__).resolve().parent
wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(sys.argv[1]).resolve()
cases = sys.argv[2:] or ["gaas", "zno", "si", "ni", "al", "mg"]
env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "4"))
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat")
failed = []

# the cells of GaAs and wurtzite ZnO are those of compare_berry.py
_berry = (here / "compare_berry.py").read_text()
GAAS, ZNO = (re.search(rf'^{which} = """(.*?)"""', _berry, re.S | re.M).group(1) for which in ("GAAS", "ZNO"))

# name: struct text, k-points of the original cycle, spins, k-points and upper limit for (f), charge convergence
CASES = {
    "gaas": (GAAS, "200", False, 1000, 3.0, "0.0001"),
    "zno": (ZNO, "200", False, 300, 3.0, "0.0005"),
    "si": ((here / "golden/phonons_si/si.struct").read_text(), "200", False, 1000, 3.0, "0.0001"),
    "ni": ((here / "golden/hubbard_ni/ni.struct").read_text(), "500", True, 500, 3.0, "0.0001"),
}
# aluminium, fcc: the struct file of nickel with another atom and lattice constant
CASES["al"] = (CASES["ni"][0].replace("ni_fll", "al_fcc").replace("  6.650000  6.650000  6.650000", "  7.650000  7.650000  7.650000")
               .replace("Ni         NPT=  781  R0=0.00005000 RMT=    2.2000   Z: 28.0", "Al         NPT=  781  R0=0.00010000 RMT=    2.5000   Z: 13.0"),
               "500", False, 1000, 3.0, "0.0001")
# magnesium, hexagonal close packed: a metal whose axes differ (a = 3.2094, c = 5.2105 angstrom)
MG = """mg_hcp
H   LATTICE,NONEQUIV.ATOMS:  1
MODE OF CALC=RELA unit=bohr
  6.064900  6.064900  9.846400 90.000000 90.000000120.000000
ATOM  -1: X=0.33333333 Y=0.66666667 Z=0.25000000
          MULT= 2          ISPLIT= 4
      -1: X=0.66666667 Y=0.33333333 Z=0.75000000
Mg         NPT=  781  R0=0.00010000 RMT=    2.6000   Z: 12.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   0      NUMBER OF SYMMETRY OPERATIONS
"""
CASES["mg"] = (MG, "500", False, 1000, 3.0, "0.0005")
METALS = {"ni", "al", "mg"}


def run(d, *cmd, original=False, may_fail=False, threads=None):
    if original:
        e = dict(ref, OMP_NUM_THREADS=threads) if threads else ref
        return subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(cmd)], cwd=d, env=e, capture_output=True, text=True)
    out = subprocess.run([str(wienx), *cmd], cwd=d, env=env, capture_output=True, text=True)
    if out.returncode != 0 and not may_fail:
        sys.exit(f"wienx {' '.join(cmd)} in {d}:\n{out.stdout[-2000:]}\n{out.stderr[-2000:]}")
    return out


def report(ok, text):
    print(("ok      " if ok else "DIFFERS ") + text, flush=True)
    if not ok: failed.append(text)


def original(d, name, struct, numk, sp, cc):
    """The cycle of the original and its optics chain with the templates."""
    spins = ["up", "dn"] if sp else [""]
    if all((d / f"{name}.epsilon{s}").exists() for s in spins):
        return
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    (d / f"{name}.struct").write_text(struct)
    run(d, "init_lapw", "-b", "-numk", numk, *(["-sp"] if sp else []), original=True)
    c = "-c" if (d / f"{name}.in1c").exists() and (d / f"{name}.in1c").stat().st_size > 0 else ""
    if not sp:
        # dstart of the original is not deterministic: sometimes it ends without its last lines
        for _ in range(20):
            if "Normalization of interstitial" in (d / f"{name}.outputd").read_text(errors="replace"): break
            run(d, "x", "dstart", c, original=True)
    out = run(d, "runsp_lapw" if sp else "run_lapw", "-ec", "0.000001", "-cc", cc, original=True)
    if out.returncode != 0:
        sys.exit(f"{name}: the cycle of the original failed:\n{out.stdout[-1500:]}")
    for extension in ["inop", "injoint", "inkram"]:
        shutil.copy(wienroot / f"SRC_templates/case.{extension}", d / f"{name}.{extension}")
    inop = (d / f"{name}.inop").read_text().replace("\nOFF", "\nON ")
    (d / f"{name}.inop").write_text(inop)
    for s in spins:
        run(d, "x", "lapw1", c, f"-{s}" if s else "", original=True, threads="1")
    for s in spins:
        flag = f"-{s}" if s else ""
        for step in (["lapw2", c, "-fermi", flag], ["optic", c, flag], ["joint", flag], ["kram", flag]):
            out = run(d, "x", *step, original=True, threads="1")
            if out.returncode != 0:
                sys.exit(f"{name}: x {' '.join(step)} of the original failed:\n{out.stdout[-1500:]}{out.stderr[-1500:]}")
    for s in spins:
        if not (d / f"{name}.epsilon{s}").exists():
            sys.exit(f"{name}: the original wrote no {name}.epsilon{s}")


def columns(path):
    return [[float(x) for x in line.split()] for line in path.read_text().splitlines() if line.strip() and not line.startswith("#")]


def heads(path):
    return [line.rstrip() for line in path.read_text().splitlines()[:9] if line.startswith("#")]


def diagonal_columns(path):
    """The columns of a file of kram that belong to xx, yy or zz, from the line that names them."""
    for line in path.read_text().split("\n"):
        if line.startswith("# Energy"):
            names = line[1:].replace("Energy [eV]", "Energy").split()
            return [i for i, x in enumerate(names) if i > 0 and x[-3:] in ("_xx", "_yy", "_zz")]
    return []


def compare_columns(a, b, only=None):
    """Largest difference over all columns but the first (or over those of `only`), relative to the largest value of
    its column; and of the first (the energies) as it is."""
    a, b = columns(a), columns(b)
    if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)) or only == []:
        return float("inf"), float("inf")
    worst = 0.0
    for i in (range(1, len(a[0])) if only is None else only):
        largest = max(abs(row[i]) for row in a) or 1.0
        worst = max(worst, max(abs(x[i] - y[i]) for x, y in zip(a, b)) / largest)
    return worst, max(abs(x[0] - y[0]) for x, y in zip(a, b))


def symmat(path):
    out = []
    for line in path.read_text().split("\n")[1:]:
        if "KP:" in line or not line.strip(): continue
        out.append([float(line[11 + 13 * i:24 + 13 * i]) for i in range((len(line) - 11) // 13)])
    return out


def first_point(path):
    """How many rows of case.symmat belong to the first k-point."""
    count = 0
    for line in path.read_text().split("\n")[1:]:
        if "KP:" in line:
            if count: break
            continue
        if line.strip(): count += 1
    return count


# The table of the step function of the original's optic (D-41) is right for the first k-point only. How far its
# elements are off at the others depends on the crystal: 1e-5 for the others, 1e-4 for aluminium and 3e-5 for
# magnesium, whose states are plane waves between the spheres. The first k-point has to agree in every case.
LATER_POINTS = {"al": 1e-4, "mg": 3e-5}


def mommat(path):
    out, k = {}, 0
    for line in path.read_text().splitlines():
        if "KP:" in line:
            k = int(line.split()[1]); continue
        p = line.split()
        if len(p) == 9:
            try: out[(k, int(p[0]), int(p[1]))] = [complex(float(p[2 + 2 * i]), float(p[3 + 2 * i])) for i in range(3)]
            except ValueError: pass
    return out


def linked(d, source, name, extensions):
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    for extension in extensions:
        if (source / f"{name}.{extension}").exists():
            shutil.copy(source / f"{name}.{extension}", d / f"{name}.{extension}")


def numbers(path):
    """The rows of a file that are numbers throughout."""
    rows = []
    for line in path.read_text().splitlines():
        try:
            row = [float(x) for x in line.split()]
        except ValueError:
            continue
        if row: rows.append(row)
    return rows


def relative(a, b):
    """Largest difference of two tables, value by value, relative to the larger of the two (or one)."""
    if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
        return float("inf")
    return max(abs(x - y) / max(abs(x), abs(y), 1.0) for r, q in zip(a, b) for x, y in zip(r, q))


def plasma_of(path):
    """The plasma frequencies of case.outputjoint: the numbers after the line with w_p."""
    lines = path.read_text().splitlines()
    at = max(i for i, line in enumerate(lines) if "w_p_" in line)
    return next([float(x) for x in line.split()] for line in lines[at + 1:] if line.strip())


def drude(name, o, b, s, flag, label):
    """(h) and (i): the electrons at the Fermi energy, on the files of the original."""
    columns = int((o / f"{name}.mat_diag{s}").read_text()[10])
    damping = " ".join(["0.1"] * columns)
    injoint = f"    1  9999 9999\n   0.0000    0.00100   1.0000\neV\n     7\n     {columns}\n   {damping}\n"
    # the original in a copy of its files: the directory of the cycle keeps its case.joint
    t = work / name / f"drude_original{s}" / name
    linked(t, o, name, ["struct", "kgen", f"weight{s}", f"symmat{s}", f"mat_diag{s}"])
    (t / f"{name}.injoint").write_text(injoint)
    out = run(t, "x", "joint", *flag, original=True, threads="1")
    sigma = sorted(t.glob(f"{name}.sigma_intra*{s}"))
    if out.returncode != 0 or not sigma:
        report(False, f"(h) {label}: joint of the original with switch 7 failed: {out.stdout[-300:]}"); return None
    w = work / name / f"drude{s}" / name
    linked(w, o, name, ["struct", "kgen", f"weight{s}", f"mat_diag{s}"])
    (w / f"{name}.injoint").write_text(injoint)
    run(w, "joint", name, *flag, "-as-wien2k")
    theirs, ours = plasma_of(t / f"{name}.outputjoint{s}"), plasma_of(w / f"{name}.outputjoint{s}")
    curves = relative(numbers(t / f"{name}.joint{s}"), numbers(w / f"{name}.joint{s}"))
    conductivity = relative(numbers(sigma[0]), numbers(w / f"{name}.sigma_intra{s}"))
    run(w, "joint", name, *flag)
    right = numbers(w / f"{name}.sigma_intra{s}")
    ratio = numbers(sigma[0])[0][1] / right[0][1]
    # and from the elements of wienx optic in full, with the terms the original loses and without its table
    f = work / name / f"drude_full{s}" / name
    linked(f, o, name, ["struct", "kgen", f"weight{s}"])
    shutil.copy(b / f"{name}.mat_diag{s}", f / f"{name}.mat_diag{s}")
    (f / f"{name}.injoint").write_text(injoint)
    run(f, "joint", name, *flag)
    full = plasma_of(f / f"{name}.outputjoint{s}")
    # six digits are printed, and pi is a single precision number in joint
    report(theirs == ours and curves <= 2e-5 and conductivity <= 2e-5 and abs(ratio - 13.605698 ** 2) < 0.02,
           f"(h) {label}: joint with switch 7 on the files of the original: plasma frequency {' '.join(f'{x:.4f}' for x in ours)} eV (the original: "
           f"{' '.join(f'{x:.4f}' for x in theirs)}), Drude curves of case.joint within {curves:.1e}, case.sigma_intra with -as-wien2k within {conductivity:.1e}; "
           f"without it the conductivity is smaller by {ratio:.2f} = 13.6057² (the original's in eV is too large by that). From the elements of wienx optic in full: "
           f"{' '.join(f'{x:.4f}' for x in full)} eV")
    # (i) kram with this Drude term on the interband case.joint of the original
    inkram = f"  0.1\n  0.0\n  1\n {' '.join(f'{x:.4f}' for x in theirs)}\n {damping}\n"
    t = work / name / f"drude_kram_original{s}" / name
    linked(t, o, name, ["struct", f"joint{s}"])
    (t / f"{name}.inkram").write_text(inkram)
    out = run(t, "x", "kram", *flag, original=True, threads="1")
    files = ["epsilon", "sigmak", "absorp", "eloss", "refraction", "reflectivity", "sumrules"]
    if out.returncode != 0 or not (t / f"{name}.epsilon{s}").exists():
        report(False, f"(i) {label}: kram of the original with a Drude term failed: {out.stdout[-300:]}"); return theirs
    results = {}
    for switch in (["-as-wien2k"], []):
        k = work / name / f"drude_kram{'_as' if switch else ''}{s}" / name
        linked(k, t, name, ["struct", f"joint{s}", "inkram"])
        run(k, "kram", name, *flag, *switch)
        results[bool(switch)] = {x: relative(numbers(t / f"{name}.{x}{s}"), numbers(k / f"{name}.{x}{s}")) for x in files}
        if switch:
            same_heads = all(heads(t / f"{name}.{x}{s}") == heads(k / f"{name}.{x}{s}") for x in files[:-1])
    worst = max(results[True].values())
    others = max(v for x, v in results[False].items() if x != "absorp")
    report(worst == 0.0 and same_heads and others == 0.0 and results[False]["absorp"] > 0.1,
           f"(i) {label}: the seven files of wienx kram -as-wien2k with the Drude term on case.joint of the original: largest difference {worst:.1e}, heads "
           f"{'the same' if same_heads else 'DIFFERENT'}; without the switch only case.absorp differs (by up to {results[False]['absorp']:.2f} of its values: the "
           f"original leaves the Drude term out of the absorption coefficient)")
    return theirs


def with_drude(name, g, c, sp, points, above):
    """(j): `wienx optics -drude` against joint with switch 6 and kram with the Drude term, on the mesh of (g)."""
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    o = work / name / "original" / name
    h = work / name / "spectra_drude" / name
    linked(h, o, name, extensions)
    # -refine 1: the plasma frequency on the k-points themselves, as joint has it (without it: check (k))
    out = run(h, "optics", name, "-numk", str(points), "-de", str(above), "-drude", "0.1", "-refine", "1", may_fail=True)
    if out.returncode != 0:
        report(False, f"(j) {name}: wienx optics -drude failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((h / f"{name}.optics.json").read_text())
    order = ["xx", "yy", "zz", "xy", "xz", "yz"]
    ours = [0.0] * 3
    for component in found["components"]:
        for member in component["members"]:
            if component["diagonal"]: ours[order.index(member)] = component["plasma_frequency_ev"]
    spins = ["up", "dn"] if sp else [""]
    squares = [0.0] * 3
    for s in spins:
        d = work / name / f"chain_drude{s}" / name
        linked(d, g, name, ["struct", "kgen", f"weight{s}", f"mat_diag{s}"])
        (d / f"{name}.injoint").write_text("    1  9999 9999\n   0.0000    0.00100   1.0000\neV\n     6\n     6\n   0.1 0.1 0.1 0.1 0.1 0.1\n")
        run(d, "joint", name, *([f"-{s}"] if s else []))
        for i, x in enumerate(plasma_of(d / f"{name}.outputjoint{s}")): squares[i] += x * x
    chain = [x ** 0.5 for x in squares]
    # ours has the states that are degenerate at a k-point taken together (the trace of the squared momentum over
    # them, which does not depend on how the diagonalisation mixed them): never less than what joint has from
    # case.mat_diag. The number of joint is kept beside it for every spin.
    as_joint = [sum(spin["plasma_frequency_squared_as_joint_ev2"][i] for spin in found["spins"]) ** 0.5 for i in range(3)]
    worst = max(abs(x - y) for x, y in zip(as_joint, chain))
    together = max(x - y for x, y in zip(ours, as_joint))
    lower = min(x - y for x, y in zip(ours, as_joint))
    k = work / name / "chain_drude_kram" / name
    linked(k, g, name, ["struct", "joint"])
    (k / f"{name}.inkram").write_text(f"  {found['broadening_ev']}\n  0.0\n  1\n {' '.join(repr(x) for x in ours)} 0 0 0\n 0.1 0.1 0.1 0.1 0.1 0.1\n")
    run(k, "kram", name)
    table = numbers(k / f"{name}.epsilon")
    curves = 0.0
    for component in found["components"]:
        for member in component["members"]:
            m = order.index(member)
            for key, column in (("epsilon_re", 1 + 2 * m), ("epsilon_im", 2 + 2 * m)):
                curves = max(curves, max(abs(table[i][column] - v) / max(abs(v), 1.0) for i, v in enumerate(component[key])))
    low = found["components"][0]["reflectivity"][0]
    report(worst <= 2e-4 and lower >= -1e-9 and curves <= 2e-3 and found["intraband"] is True and found["plasma_frequency_mesh"] is None and low > 0.9,
           f"(j) {name}: wienx optics -drude 0.1 -refine 1, {points} k-points: plasma frequency as joint has it {' '.join(f'{x:.4f}' for x in as_joint)} eV; joint with switch 6 on the same mesh"
           f"{', the squares of the two spins added' if sp else ''}: {' '.join(f'{x:.4f}' for x in chain)}; with the degenerate states of a k-point taken together "
           f"{' '.join(f'{x:.4f}' for x in ours)} (up to {together:.4f} more); the dielectric function against kram with that Drude term "
           f"within {curves:.1e} of each value (the energies of case.joint again: 3e-4 of the lowest one, where the Drude term goes with its inverse cube); "
           f"reflectivity at {found['energies_ev'][0]:.3f} eV {low:.3f}")


# What the finer mesh of k.p may differ by from lapw1 on the same mesh: the Fermi energy in Ry and the plasma
# frequency as a fraction. The d bands of nickel are met less well than the bands of the sp metals.
FINER = {"ni": (1.0e-3, 0.03)}


def finer(name, o, c, sp, points, above):
    """(k): the plasma frequency on the finer mesh of k.p against lapw1, lapw2, optic and joint on that mesh."""
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    h = work / name / "finer" / name
    linked(h, o, name, extensions)
    out = run(h, "optics", name, "-numk", str(points), "-de", str(above), "-refine", "3", may_fail=True)
    if out.returncode != 0:
        report(False, f"(k) {name}: wienx optics -refine 3 failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((h / f"{name}.optics.json").read_text())
    mesh = found["plasma_frequency_mesh"]
    order = ["xx", "yy", "zz", "xy", "xz", "yz"]
    ours = [0.0] * 3
    for component in found["components"]:
        for member in component["members"]:
            if component["diagonal"]: ours[order.index(member)] = component["plasma_frequency_ev"]
    on_the_mesh = [sum(spin["plasma_frequency_squared_on_the_mesh_ev2"][i] for spin in found["spins"]) ** 0.5 for i in range(3)]
    d = work / name / "finer_direct" / name
    linked(d, o, name, extensions)
    in1 = d / f"{name}.in1{'c' if c else ''}"
    lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in in1.read_text().splitlines()]
    in1.write_text("\n".join(lines) + "\n")
    (d / f"{name}.inop").write_text("99999 1\n-1000.0 1000.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
    (d / f"{name}.injoint").write_text("    1  9999 9999\n   0.0000    0.00100   1.0000\neV\n     6\n     6\n   0.1 0.1 0.1 0.1 0.1 0.1\n")
    spins = ["up", "dn"] if sp else [""]
    flags = lambda s: [f"-{s}"] if s else []
    run(d, "kgen", name, "-div", *(str(x) for x in mesh["divisions"]))
    for s in spins: run(d, "lapw1", name, *c, *flags(s))
    fermi = None
    for s in spins:
        said = run(d, "lapw2", name, *c, "-fermi", *flags(s)).stdout
        fermi = float(re.search(r"Fermi energy\s+(-?[0-9.]+)", said).group(1))
    squares = [0.0] * 3
    for s in spins:
        run(d, "optic", name, *c, *flags(s)); run(d, "joint", name, *flags(s))
        for i, x in enumerate(plasma_of(d / f"{name}.outputjoint{s}")): squares[i] += x * x
    direct = [x ** 0.5 for x in squares]
    energy = abs(mesh["fermi_ry"] - fermi)
    worst = max(abs(x - y) / y for x, y in zip(ours, direct))
    coarse = max(abs(x - y) / y for x, y in zip(on_the_mesh, direct))
    allowed = FINER.get(name, (5.0e-4, 0.01))
    report(energy <= allowed[0] and worst <= allowed[1] and mesh["refinement"] == 3,
           f"(k) {name}: wienx optics -refine 3, {points} k-points and {mesh['kpoints']} of k.p ({mesh['irreducible_kpoints']} irreducible, divisions "
           f"{' '.join(str(x) for x in mesh['divisions'])}): plasma frequency {' '.join(f'{x:.4f}' for x in ours)} eV, Fermi energy {mesh['fermi_ry']:.5f} Ry; lapw1, lapw2 -fermi, "
           f"optic and joint with switch 6 on that mesh: {' '.join(f'{x:.4f}' for x in direct)} eV, {fermi:.5f} Ry (apart by {worst:.1e} of the frequency and {energy:.1e} Ry; "
           f"on the {points} k-points themselves {' '.join(f'{x:.4f}' for x in on_the_mesh)} eV, {coarse:.1e} apart). The bands of k.p meet the eigenvalues of the neighbouring "
           f"k-points within {mesh['rms_difference_at_neighbours_ry'] * 1000:.2f} mRy (root mean square; {mesh['largest_difference_at_neighbours_ry'] * 1000:.2f} at most, "
           f"{mesh['largest_difference_at_neighbours_unfitted_ry'] * 1000:.2f} before the fit of the states left out)")


# (l): largest difference allowed of the dielectric function (of the largest value of its curve) and of the static
# constant. k.p between the k-points is an approximation, and these are its measured sizes: nickel's d bands are
# the hardest (their bands miss the neighbouring k-points by some 18 mRy, which the result says); zinc oxide starts
# from 300 k-points only (8 x 8 x 4), magnesium has many crossings of bands near the Fermi energy.
WIDER = {"ni": (0.1, 0.0), "mg": (0.02, 0.0), "zno": (0.02, 5e-3)}


def wider(name, o, c, sp, points, above):
    """(l): the transitions on the finer mesh of k.p against lapw1, lapw2, optic, joint and kram on that mesh."""
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    h = work / name / "wider" / name
    linked(h, o, name, extensions)
    out = run(h, "optics", name, "-numk", str(points), "-de", str(above), "-refine", "1", "-finer", "3", may_fail=True)
    if out.returncode != 0:
        report(False, f"(l) {name}: wienx optics -finer 3 failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((h / f"{name}.optics.json").read_text())
    mesh = found["transitions_mesh"]
    kept = all((h / f"{name}.{x}").read_bytes() == (o / f"{name}.{x}").read_bytes() for x in ["klist", "kgen", "in1c" if c else "in1"])
    coarse = json.loads((work / name / "spectra" / name / f"{name}.optics.json").read_text())
    g = work / name / "wider_direct" / name
    linked(g, o, name, extensions)
    in1 = g / f"{name}.in1{'c' if c else ''}"
    lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in in1.read_text().splitlines()]
    in1.write_text("\n".join(lines) + "\n")
    (g / f"{name}.inop").write_text("99999 1\n-1000.0 1000.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
    rydberg = 13.605697631835938
    step = (found["energies_ev"][1] - found["energies_ev"][0]) / 2 / rydberg
    (g / f"{name}.injoint").write_text(f"    1  9999 9999\n   0.0000    {step:.8f}   {found['transitions_up_to_ev'] / rydberg + 0.4 * step:.8f}\neV\n     4\n     6\n")
    (g / f"{name}.inkram").write_text(f"  {found['broadening_ev']}\n  0.0\n  0\n")
    spins = ["up", "dn"] if sp else [""]
    flags = lambda s: [f"-{s}"] if s else []
    run(g, "kgen", name, "-div", *(str(x) for x in mesh["divisions"]))
    for s in spins: run(g, "lapw1", name, *c, *flags(s))
    fermi = None
    for s in spins:
        said = run(g, "lapw2", name, *c, "-fermi", *flags(s)).stdout
        fermi = float(re.search(r"Fermi energy\s+(-?[0-9.]+)", said).group(1))
    for s in spins:
        run(g, "optic", name, *c, *flags(s)); run(g, "joint", name, *flags(s))
    if sp:
        up, dn = ((g / f"{name}.joint{s}").read_text().splitlines() for s in spins)
        if len(up) != len(dn):
            report(False, f"(l) {name}: the joint files of the two spins have {len(up)} and {len(dn)} lines"); return
        rows = up[:3]
        for a, b in zip(up[3:], dn[3:]):
            rows.append(a[:13] + "".join(f" {float(a[13 + 19 * i:32 + 19 * i]) + float(b[13 + 19 * i:32 + 19 * i]):18.8E}" for i in range(6)))
        (g / f"{name}.joint").write_text("\n".join(rows) + "\n")
    run(g, "kram", name)
    table = columns(g / f"{name}.epsilon")
    energies = found["energies_ev"]
    if len(table) < len(energies) or max(abs(table[i][0] - e) for i, e in enumerate(energies)) > 2e-5 or coarse["energies_ev"][:10] != energies[:10]:
        report(False, f"(l) {name}: the energies of case.optics.json are not those of the chain"); return
    # a metal without its Drude term: below the first transitions the curves are set by a few k-points at the Fermi energy
    first = next(i for i, e in enumerate(energies) if e >= (0.5 if found["metal"] else 0.0))
    order = ["xx", "yy", "zz", "xy", "xz", "yz"]
    worst, unrefined, statics = 0.0, 0.0, []
    for component, before in zip(found["components"], coarse["components"]):
        if not component["diagonal"]: continue
        m = order.index(component["members"][0])
        for key, column in (("epsilon_re", 1 + 2 * m), ("epsilon_im", 2 + 2 * m)):
            n = min(len(energies), len(before[key]))
            largest = max(abs(row[column]) for row in table[first:len(energies)]) or 1.0
            worst = max(worst, max(abs(table[i][column] - component[key][i]) for i in range(first, len(energies))) / largest)
            unrefined = max(unrefined, max(abs(table[i][column] - before[key][i]) for i in range(first, n)) / largest)
        if not found["metal"]:
            statics.append((component["label"], component["static"], before["static"], table[0][1 + 2 * m]))
    energy = abs(mesh["fermi_ry"] - fermi)
    allowed, allowed_static = WIDER.get(name, (0.01, 2e-3))
    static = max((abs(x[1] - x[3]) / x[3] for x in statics), default=0.0)
    report(worst <= allowed and worst < 0.5 * unrefined and static <= allowed_static and (energy <= 1e-3 or not found["metal"]) and mesh["refinement"] == 3 and kept,
           f"(l) {name}: wienx optics -finer 3, {points} k-points and {mesh['kpoints']} of k.p ({mesh['irreducible_kpoints']} irreducible, divisions "
           f"{' '.join(str(x) for x in mesh['divisions'])}) against lapw1, lapw2 -fermi, optic, joint and kram on that mesh: the dielectric function (xx, yy, zz"
           f"{', from 0.5 eV' if found['metal'] else ''}) differs by {worst:.1e} of the largest value of its curve; summed on the {points} k-points themselves by {unrefined:.1e}"
           + "".join(f"; static constant {label}: {ours:.4f}, on that mesh {direct:.4f}, on the {points} k-points {before:.4f}" for label, ours, before, direct in statics)
           + (f"; Fermi energy {mesh['fermi_ry']:.5f} against {fermi:.5f} Ry" if found["metal"] else "")
           + f". The bands of k.p meet the eigenvalues of the neighbouring k-points within {mesh['rms_difference_at_neighbours_ry'] * 1000:.2f} mRy (root mean square over all bands "
           f"up to {above} Ry above the Fermi energy; {mesh['largest_difference_at_neighbours_ry'] * 1000:.1f} at most){'' if mesh['neighbours_met'] else ', which the result marks as too much'}")


def spectra(name, o, c, sp, points, above):
    """(g): what `wienx optics` writes for the plot against the chain of the separate programs."""
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    h = work / name / "spectra" / name
    linked(h, o, name, extensions)
    out = run(h, "optics", name, "-numk", str(points), "-de", str(above), may_fail=True)
    if out.returncode != 0:
        report(False, f"(g) {name}: wienx optics failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((h / f"{name}.optics.json").read_text())
    kept = all((h / f"{name}.{x}").read_bytes() == (o / f"{name}.{x}").read_bytes() for x in ["klist", "kgen", "in1c" if c else "in1"])
    left = sorted(x.name for x in h.iterdir() if x.name.endswith(".of_the_mesh"))
    g = work / name / "chain_ev" / name
    linked(g, o, name, extensions)
    in1 = g / f"{name}.in1{'c' if c else ''}"
    lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in in1.read_text().splitlines()]
    in1.write_text("\n".join(lines) + "\n")
    (g / f"{name}.inop").write_text("99999 1\n-1000.0 1000.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
    # the energies of the file: every second point of the mesh of joint
    # case.injoint gives them in Ry whatever the unit of the output; the Rydberg of joint is a single precision number
    rydberg = 13.605697631835938
    step = (found["energies_ev"][1] - found["energies_ev"][0]) / 2 / rydberg
    (g / f"{name}.injoint").write_text(f"    1  9999 9999\n   0.0000    {step:.8f}   {found['transitions_up_to_ev'] / rydberg + 0.4 * step:.8f}\neV\n     4\n     6\n")
    (g / f"{name}.inkram").write_text(f"  {found['broadening_ev']}\n  0.0\n  0\n")
    spins = ["up", "dn"] if sp else [""]
    flags = lambda s: [f"-{s}"] if s else []
    run(g, "kgen", name, "-n", str(points))
    for s in spins: run(g, "lapw1", name, *c, *flags(s))
    for s in spins: run(g, "lapw2", name, *c, "-fermi", *flags(s))
    for s in spins:
        run(g, "optic", name, *c, *flags(s)); run(g, "joint", name, *flags(s))
    if sp:
        # addjoint-updn_lapw: three lines of head, an energy of 13 characters, columns of 19
        up, dn = ((g / f"{name}.joint{s}").read_text().splitlines() for s in spins)
        if len(up) != len(dn):
            report(False, f"(g) {name}: the joint files of the two spins have {len(up)} and {len(dn)} lines"); return
        rows = up[:3]
        for a, b in zip(up[3:], dn[3:]):
            rows.append(a[:13] + "".join(f" {float(a[13 + 19 * i:32 + 19 * i]) + float(b[13 + 19 * i:32 + 19 * i]):18.8E}" for i in range(6)))
        (g / f"{name}.joint").write_text("\n".join(rows) + "\n")
    run(g, "kram", name)
    table = columns(g / f"{name}.epsilon")
    energies = found["energies_ev"]
    order = ["xx", "yy", "zz", "xy", "xz", "yz"]
    worst, said = 0.0, []
    if len(table) < len(energies) or max(abs(table[i][0] - e) for i, e in enumerate(energies)) > 2e-5:
        report(False, f"(g) {name}: the energies of case.optics.json are not those of the chain"); return
    for component in found["components"]:
        for member in component["members"]:
            m = order.index(member)
            for key, column in (("epsilon_re", 1 + 2 * m), ("epsilon_im", 2 + 2 * m)):
                largest = max(abs(row[column]) for row in table[:len(energies)]) or 1.0
                worst = max(worst, max(abs(table[i][column] - v) for i, v in enumerate(component[key])) / largest)
        said.append(component["label"])
    # the other curves follow from these two: the files of kram written beside the JSON are compared with the chain's
    # Only xx, yy and zz of them: kram makes the loss function, the refractive index and the reflectivity of an
    # off-diagonal component from that component alone, as if it were a dielectric function of its own. Where it is
    # zero by symmetry (xy of a hexagonal crystal comes out as rounding noise) the loss function is 0/0, some 1e21,
    # and says nothing about either program.
    others = max(compare_columns(h / f"{name}.{x}", g / f"{name}.{x}", diagonal_columns(g / f"{name}.{x}"))[0]
                 for x in ["sigmak", "absorp", "eloss", "refraction", "reflectivity"])
    joint = compare_columns(h / f"{name}.joint", g / f"{name}.joint")[0]
    report(joint <= 2e-5 and worst <= 2e-4 and others <= 2e-3 and kept and not left,
           f"(g) {name}: wienx optics, {points} k-points, states up to {above} Ry, {len(energies)} energies up to {energies[-1]:.2f} eV, components {'; '.join(said)}"
           f"{', metal' if found['metal'] else ''}{', two spins added' if sp else ''}: case.joint against the chain's {joint:.1e} of the largest value; the dielectric function "
           f"{worst:.1e} and xx, yy, zz of the files of the other spectra {others:.1e} (kram of the chain reads the energies from case.joint, which has them to 1e-5 eV; wienx optics "
           f"keeps them in full); files of the cycle {'put back' if kept and not left else 'NOT put back'}")
    if name in METALS:
        with_drude(name, g, c, sp, points, above)
        finer(name, o, c, sp, points, above)
    wider(name, o, c, sp, points, above)


def one(name):
    struct, numk, sp, points, above, cc = CASES[name]
    o = work / name / "original" / name
    original(o, name, struct, numk, sp, cc)
    c = ["-c"] if (o / f"{name}.in1c").exists() and (o / f"{name}.in1c").stat().st_size > 0 else []
    for s in (["up", "dn"] if sp else [""]):
        flag = [f"-{s}"] if s else []
        label = f"{name}{' ' + s if s else ''}"
        states = ["struct", "inop", "in1", "in1c", f"vsp{s}", f"vector{s}", "injoint", "inkram", f"weight{s}", "kgen"]
        # (a) as WIEN2k
        a = work / name / f"as{s}" / name
        linked(a, o, name, states)
        run(a, "optic", name, *c, *flag, "-as-wien2k")
        theirs, ours = symmat(o / f"{name}.symmat{s}"), symmat(a / f"{name}.symmat{s}")
        same = len(theirs) == len(ours)
        worst = max(abs(x - y) for r, q in zip(theirs, ours) for x, y in zip(r, q)) if same else float("inf")
        n = first_point(o / f"{name}.symmat{s}")
        at_first = max(abs(x - y) for r, q in zip(theirs[:n], ours[:n]) for x, y in zip(r, q)) if same else float("inf")
        later = LATER_POINTS.get(name, 1e-5)
        report(same and worst <= later and at_first <= 5e-6,
               f"(a) {label}: case.symmat of wienx optic -as-wien2k, {len(theirs)} pairs of bands: largest difference {worst:.1e}, at the first k-point {at_first:.1e}")
        m_theirs, m_as = mommat(o / f"{name}.mommat2{s}"), mommat(a / f"{name}.mommat2{s}")
        worst = max(abs(x - y) for key in m_theirs for x, y in zip(m_theirs[key], m_as.get(key, [9e9] * 3)))
        # planew of the original fills its table of the step function for the first k-point and reads a margin of
        # two that it never fills at the later ones: its elements are off by up to 1e-5 there
        at_first = max(abs(x - y) for key in m_theirs if key[0] == 1 for x, y in zip(m_theirs[key], m_as.get(key, [9e9] * 3)))
        report(m_theirs.keys() == m_as.keys() and worst <= 3 * later and at_first <= 6e-6,
               f"(a) {label}: the complex elements, {len(m_theirs)} pairs: largest difference {worst:.1e}, at the first k-point {at_first:.1e}")
        # (b) in full
        b = work / name / f"full{s}" / name
        linked(b, o, name, states)
        run(b, "optic", name, *c, *flag)
        m_full = mommat(b / f"{name}.mommat2{s}")
        worst, at = max((max(abs(x - y) for x, y in zip(m_theirs[key], m_full[key])), key) for key in m_theirs)
        imaginary = lambda m: max(abs(v.imag) for key, p in m.items() if key[1] == key[2] for v in p)
        report(imaginary(m_full) <= 5e-5,
               f"(b) {label}: wienx optic in full: imaginary parts of the diagonal elements at most {imaginary(m_full):.1e} "
               f"(the original: {imaginary(m_theirs):.1e}); largest difference to the original {worst:.2e} in bands {at[1]}, {at[2]} of k-point {at[0]}")
        run(b, "joint", name, *flag); run(b, "kram", name, *flag)
        moved, _ = compare_columns(o / f"{name}.epsilon{s}", b / f"{name}.epsilon{s}")
        report(moved <= 1e-2, f"(b) {label}: the dielectric function below 13.6 eV from the full elements differs from the original's by at most {moved:.1e} of its largest value")
        # (c) joint
        j = work / name / f"joint{s}" / name
        linked(j, o, name, ["struct", "injoint", f"symmat{s}", f"weight{s}", "kgen"])
        run(j, "joint", name, *flag)
        worst, energies = compare_columns(o / f"{name}.joint{s}", j / f"{name}.joint{s}")
        report(worst <= 2e-7 and energies == 0.0 and heads(o / f"{name}.joint{s}") == heads(j / f"{name}.joint{s}"),
               f"(c) {label}: case.joint of wienx joint on the files of the original: largest difference {worst:.1e} of the largest value, energies {energies:.0e} "
               f"(pi is a single precision number in joint: 5.6e-8)")
        # (d) kram
        k = work / name / f"kram{s}" / name
        linked(k, o, name, ["inkram", f"joint{s}"])
        run(k, "kram", name, *flag)
        worst, same_heads = 0.0, True
        for extension in ["epsilon", "sigmak", "absorp", "eloss", "refraction", "reflectivity", "sumrules"]:
            difference, energies = compare_columns(o / f"{name}.{extension}{s}", k / f"{name}.{extension}{s}")
            worst = max(worst, difference, energies)
            same_heads = same_heads and heads(o / f"{name}.{extension}{s}") == heads(k / f"{name}.{extension}{s}")
        report(worst == 0.0 and same_heads, f"(d) {label}: the seven files of wienx kram on case.joint of the original: largest difference {worst:.1e}, heads {'the same' if same_heads else 'differ'}")
        # (e) the original reads our file
        e = work / name / f"read{s}" / name
        linked(e, o, name, ["struct", "injoint", f"weight{s}", "kgen"])
        shutil.copy(a / f"{name}.symmat{s}", e / f"{name}.symmat{s}")
        out = run(e, "x", "joint", *flag, original=True, threads="1")
        if (e / f"{name}.joint{s}").exists() and (e / f"{name}.joint{s}").stat().st_size > 0:
            worst, _ = compare_columns(o / f"{name}.joint{s}", e / f"{name}.joint{s}")
            report(worst <= 2 * later, f"(e) {label}: joint of the original on case.symmat of wienx optic -as-wien2k: largest difference {worst:.1e} of the largest value")
        else:
            report(False, f"(e) {label}: joint of the original did not read case.symmat of wienx: {out.stdout[-300:]}")
        if name in METALS:
            diagonal = relative(numbers(o / f"{name}.mat_diag{s}"), numbers(a / f"{name}.mat_diag{s}"))
            report(diagonal <= later, f"(h) {label}: case.mat_diag of wienx optic -as-wien2k: largest difference {diagonal:.1e}")
            drude(name, o, b, s, flag, label)
    spectra(name, o, c, sp, points, above)
    # (f) the static limit
    f = work / name / "static" / name
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    linked(f, o, name, extensions)
    out = run(f, "epsilon", name, "-k", str(points), "-de", str(above), may_fail=True)
    if name in METALS:
        report(out.returncode != 0 and "insulator only" in out.stderr + out.stdout, f"(f) {name}: wienx epsilon refuses the metal")
        return
    if out.returncode != 0:
        report(False, f"(f) {name}: wienx epsilon failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((f / f"{name}.epsilon0.json").read_text())
    kept = all((f / f"{name}.{x}").read_bytes() == (o / f"{name}.{x}").read_bytes() for x in ["klist", "kgen", "in1c" if c else "in1"])
    # the chain on the same k-points and states: in1 with the limit, all bands, six columns, no broadening
    g = work / name / "chain" / name
    linked(g, o, name, extensions)
    in1 = g / f"{name}.in1{'c' if c else ''}"
    lines = in1.read_text().splitlines()
    lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in lines]
    in1.write_text("\n".join(lines) + "\n")
    (g / f"{name}.inop").write_text("99999 1\n-1000.0 1000.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
    (g / f"{name}.injoint").write_text(f"    1  9999 9999\n   0.0000    0.00100   {found['transitions_up_to_ry']:.4f}\nryd\n     4\n     6\n")
    (g / f"{name}.inkram").write_text("  0.0\n  0.0\n  0\n")
    run(g, "kgen", name, "-n", str(points)); run(g, "lapw1", name, *c); run(g, "lapw2", name, *c, "-fermi")
    run(g, "optic", name, *c); run(g, "joint", name); run(g, "kram", name)
    first = columns(g / f"{name}.epsilon")[0]
    chain = [first[1], first[3], first[5]]
    ours = [found["tensor"][i][i] for i in range(3)]
    worst = max(abs(x - y) / x for x, y in zip(chain, ours))
    report(worst <= 2e-3 and kept,
           f"(f) {name}: wienx epsilon, {points} k-points, states up to {above} Ry: {ours[0]:.4f} {ours[1]:.4f} {ours[2]:.4f}; the chain optic, joint, kram without "
           f"broadening at {first[0]:.4f} Ry: {chain[0]:.4f} {chain[1]:.4f} {chain[2]:.4f} (largest difference {worst:.1e}); gap {found['gap_ry']:.4f} Ry, "
           f"sum rule {found['sum_rule_electrons']:.2f} of {found['valence_electrons']:.0f} electrons; in1, klist and kgen {'put back' if kept else 'NOT put back'}")


for case in cases:
    if case not in CASES: sys.exit(f"unknown case {case}")
    one(case)
print("all agree" if not failed else f"{len(failed)} differ")
sys.exit(1 if failed else 0)
