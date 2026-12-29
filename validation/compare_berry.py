#!/usr/bin/env python3
"""Overlaps, Berry phases, polarization and Born effective charges against wien2wannier and BerryPI.

    WIENX_PHONOPY_PYTHON=... WIENX_BERRYPI_PYTHON=... compare_berry.py WORKDIR [part...]

The reference installation (.reference/wienroot) needs, beside WIEN2k 24.1: w2w and w2wc (SRC_w2w.tar),
write_win_backend (SRC_trig.tar) and the sources of BerryPI in SRC_BerryPI/BerryPI (SRC_BerryPI.tar).
WIENX_BERRYPI_PYTHON names a Python with numpy below 2: the summary of BerryPI (version of Nov 17, 2023) ends
with a TypeError under numpy 2.

parts:
  gaas   GaAs (lattice F, two atoms, no inversion: complex), the original cycle and `berrypi -k 4 4 4`. On its
         files: (a) `wienx w2w` against case.mmn of w2w; (b) `wienx berry` against the phases and the
         polarization that BerryPI prints. The same with As moved along x, and the Born charge of As from the
         two polarizations.
  born   `wienx calculate -phonons 1,1,1 -born 4,4,4 -epsilon 10.9` on GaAs: the charges, their sum, the
         longitudinal mode. Then WIEN2k and BerryPI on the same displaced cells: (c) `wienx berry` on the files
         of the original against BerryPI; (d) the charges from the polarizations of BerryPI against those of
         WienX, both with a cycle of their own.
  spins  GaAs with As moved, calculated with two spins (runsp_lapw, `berrypi -sp`): (b) for the files of two
         spins. A magnetic insulator is not compared: ferromagnetic MnO, tried at 8.40 and 9.40 bohr, is a metal
         in PBE; WienX refuses it, BerryPI goes on with the band counts of case.scf2.
  zno    wurtzite ZnO (lattice H): (b) on the primitive cell, and the charges of the whole calculation with
         their sum and the symmetry of the tensors.
  infrared  not among the default parts: it continues copies of the jobs that born and zno left in WORKDIR.
         (e) the infrared strengths of all modes against sum Z* Z*^T / M; GaAs against Z*^2 over the reduced
         mass; the modes of ZnO that symmetry forbids; the static dielectric constant against the frequency
         of the longitudinal mode that Phonopy makes from the dipole-dipole term (Lyddane-Sachs-Teller).
"""
import json
import math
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
parts = sys.argv[2:] or ["gaas", "born", "zno", "spins"]
phonopy_python = os.environ.get("WIENX_PHONOPY_PYTHON")
berrypi_python = os.environ.get("WIENX_BERRYPI_PYTHON")
if not phonopy_python or not berrypi_python:
    sys.exit("WIENX_PHONOPY_PYTHON and WIENX_BERRYPI_PYTHON must name the Pythons that have Phonopy and numpy < 2")
env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "6"))
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{pathlib.Path(berrypi_python).parent}:{wienroot}:{os.environ['PATH']}",
           SCRATCH="./", EDITOR="cat")
C_PER_M2 = 1.602176634e-19 / 0.529177210903e-10 ** 2
BOHR = 0.529177210903
failed = []

GAAS = """gaas
F   LATTICE,NONEQUIV.ATOMS:  2
MODE OF CALC=RELA unit=bohr
 10.680000 10.680000 10.680000 90.000000 90.000000 90.000000
ATOM  -1: X=0.00000000 Y=0.00000000 Z=0.00000000
          MULT= 1          ISPLIT= 2
Ga         NPT=  781  R0=0.00005000 RMT=    2.2000   Z: 31.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
ATOM  -2: X=0.25000000 Y=0.25000000 Z=0.25000000
          MULT= 1          ISPLIT= 2
As         NPT=  781  R0=0.00005000 RMT=    2.2000   Z: 33.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   0      NUMBER OF SYMMETRY OPERATIONS
"""

# wurtzite ZnO, a = 3.2496, c = 5.2042 angstrom, u = 0.3819
ZNO = """zno
H   LATTICE,NONEQUIV.ATOMS:  2
MODE OF CALC=RELA unit=bohr
  6.140854  6.140854  9.834513 90.000000 90.000000120.000000
ATOM  -1: X=0.33333333 Y=0.66666667 Z=0.00000000
          MULT= 2          ISPLIT= 4
      -1: X=0.66666667 Y=0.33333333 Z=0.50000000
Zn         NPT=  781  R0=0.00005000 RMT=    1.9000   Z: 30.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
ATOM  -2: X=0.33333333 Y=0.66666667 Z=0.38190000
          MULT= 2          ISPLIT= 4
      -2: X=0.66666667 Y=0.33333333 Z=0.88190000
O          NPT=  781  R0=0.00010000 RMT=    1.6500   Z:  8.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   0      NUMBER OF SYMMETRY OPERATIONS
"""


def run(d, *cmd, original=False):
    if original:
        out = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(cmd)], cwd=d, env=ref, capture_output=True, text=True)
    else:
        out = subprocess.run([str(wienx), *cmd], cwd=d, env=dict(env, WIENX_PHONOPY_PYTHON=phonopy_python), capture_output=True, text=True)
        if out.returncode != 0:
            sys.exit(f"wienx {' '.join(cmd)} in {d}:\n{out.stdout[-2000:]}\n{out.stderr[-2000:]}")
    return out


def report(ok, text):
    print(("ok      " if ok else "DIFFERS ") + text, flush=True)
    if not ok: failed.append(text)


def original(d, struct, mesh, numk="200", sp=False, cc="0.0001"):
    """The cycle of WIEN2k and BerryPI in a new directory; returns what BerryPI printed."""
    kept = d / "berrypi.out"
    if os.environ.get("WIENX_REUSE") and kept.exists():  # the runs of the original of an earlier call of this script
        return kept.read_text()
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    case = d.name
    (d / f"{case}.struct").write_text(struct)
    run(d, "init_lapw", "-b", "-numk", numk, *(["-sp"] if sp else []), original=True)
    # dstart of WIEN2k 24.1 now and then leaves out the normalisation of the interstitial density (uninitialised
    # tau_mode): the run that does what the source means is the one compared
    again = 0
    complex_ = (d / f"{case}.in1c").exists()
    while "Normalization of interstitial" not in (d / f"{case}.outputd").read_text() and again < 20:
        run(d, "x", "dstart", *(["-c"] if complex_ else []), original=True); again += 1
    if again:
        print(f"note    {case}: dstart of WIEN2k was run {again} more time(s) until it normalised the interstitial density", flush=True)
    out = run(d, "runsp_lapw" if sp else "run_lapw", "-ec", "0.000001", "-cc", cc, original=True)
    if out.returncode != 0:
        sys.exit(f"the original cycle failed in {d}:\n{out.stdout[-1500:]}")
    out = run(d, "python", "-W", "ignore", str(wienroot / "SRC_BerryPI/BerryPI/berrypi"), "-k", *[str(m) for m in mesh], *(["-sp"] if sp else []), original=True)
    if "TOTAL POLARIZATION" not in out.stdout:
        sys.exit(f"BerryPI failed in {d}:\n{out.stdout[-1500:]}\n{out.stderr[-1500:]}")
    kept.write_text(out.stdout)
    return out.stdout


def printed(text):
    """What BerryPI prints with the phases wrapped to (-pi, pi]: phases of the electrons per spin along the reciprocal
    vectors, and the polarizations in Cartesian coordinates, C/m2."""
    text = text[text.index("phases are wrapped in the range [-pi"):]
    vector = lambda line: [float(x) for x in re.search(r"\[(.*)\]", line).group(1).split(",")]
    found = {"phase": []}
    summary = False
    for line in text.splitlines():
        if line.startswith("SUMMARY OF POLARIZATION"): summary = True
        if line.startswith("Berry phase wrapped (rad)") and "sp(" in line: found["phase"].append(vector(line))
        if summary and line.startswith("Electronic polarization"): found.setdefault("electronic", []).append(vector(line))
        if summary and line.startswith("Ionic polarization"): found.setdefault("ionic", []).append(vector(line))
        if line.startswith("TOTAL POLARIZATION"): found["total"] = vector(line)
    return found


def ours_on(d, source, mesh, sp=False):
    """`wienx berry` on the files of the original in `source`; returns case.berry."""
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    case = source.name
    complex_ = (source / f"{case}.in1c").exists()
    endings = ["struct", "inc", "in1c" if complex_ else "in1", "in2c" if complex_ else "in2"]
    endings += ["vspup", "vspdn", "vectorup", "vectordn"] if sp else ["vsp", "vector"]
    endings += [e for e in ("inwf", "nnkp", "mmn") if (source / f"{case}.{e}").exists() and not sp]
    for ending in endings:
        shutil.copy2(source / f"{case}.{ending}", d / f"case.{ending}")
    run(d, "berry", "case", "-k", *[str(m) for m in mesh], *(["-c"] if complex_ else []), *(["-sp"] if sp else []))
    return json.loads((d / "case.berry").read_text())


def modulo(difference, quanta):
    """The part of a Cartesian vector that no whole multiples of the quanta take away (3 by 3 system), largest element."""
    return max(abs(x) for x in reduced(difference, quanta))


def reduced(difference, quanta):
    """A Cartesian vector with the whole multiples of the quanta (one per row) taken away that bring it nearest to zero."""
    q = [[quanta[j][i] for j in range(3)] for i in range(3)]  # columns: the quanta
    det = lambda m: (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                     + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    whole = det(q)
    n = []
    for column in range(3):  # Cramer's rule
        m = [[difference[i] if j == column else q[i][j] for j in range(3)] for i in range(3)]
        n.append(det(m) / whole)
    rest = [x - round(x) for x in n]
    return [sum(q[i][j] * rest[j] for j in range(3)) for i in range(3)]


def against_berrypi(name, theirs, ours, spins=1):
    wrap = lambda x: (x + math.pi) % (2 * math.pi) - math.pi
    worst = max(abs(wrap(a - b)) for s in range(spins) for a, b in zip(theirs["phase"][s], ours["spins"][s]["phase"]))
    report(worst < 2e-6, f"{name}: Berry phases of {[s['occupied_bands'] for s in ours['spins']]} bands along the three reciprocal vectors against BerryPI "
           f"within {worst:.1e} rad ({', '.join(f'{x:.6f}' for x in ours['spins'][0]['phase'])})")
    quanta = ours["quantum_c_m2"]
    total = modulo([a - b for a, b in zip(theirs["total"], ours["total_polarization_c_m2"])], quanta)
    ionic = modulo([spins * a - b for a, b in zip(theirs["ionic"][0], ours["ionic_polarization_c_m2"])], quanta)
    report(total < 2e-6 and ionic < 2e-6, f"{name}: polarization against BerryPI up to quanta: whole within {total:.1e} C/m2, ions within {ionic:.1e} C/m2")


def mmn(path):
    lines = path.read_text().split("\n")
    bands, points, neighbours = (int(x) for x in lines[1].split())
    values, heads, at = [], [], 2
    for _ in range(points * neighbours):
        heads.append(lines[at].split()); at += 1
        for _ in range(bands * bands):
            values.append(complex(float(lines[at][:18]), float(lines[at][18:36]))); at += 1
    return heads, values


def gaas():
    o = work / "gaas" / "gaas"
    theirs = printed(original(o, GAAS, (4, 4, 4)))
    d = work / "gaas" / "ours"
    ours = ours_on(d, o, (4, 4, 4))
    # (a) the overlaps
    run(d, "w2w", "case", "-c")
    shutil.copy2(d / "case.mmn", d / "case.mmn_ours")
    (ha, a), (hb, b) = mmn(o / "gaas.mmn"), mmn(d / "case.mmn_ours")
    worst = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else float("nan")
    ordered = sorted(abs(x - y) for x, y in zip(a, b))
    report(ha == hb and worst < 5e-6, f"gaas: {len(a)} overlaps of {len(ha)} pairs of k-points against w2w: the same pairs, within {worst:.1e} "
           f"(median {ordered[len(ordered) // 2]:.1e})")
    # (b) phases and polarization
    against_berrypi("gaas", theirs, ours)
    # As moved along x
    moved = GAAS.replace("ATOM  -2: X=0.25000000", "ATOM  -2: X=0.25500000")
    o2 = work / "gaas" / "gaasd"
    theirs2 = printed(original(o2, moved, (4, 4, 4)))
    ours2 = ours_on(work / "gaas" / "oursd", o2, (4, 4, 4))
    against_berrypi("gaas, As moved by 0.0534 bohr along x", theirs2, ours2)
    volume, u = ours["volume_bohr3"], 0.005 * 10.68
    wrap = lambda x: (x + math.pi) % (2 * math.pi) - math.pi
    change = [wrap(a - b) for a, b in zip(ours2["total_phase"], ours["total_phase"])]
    vectors = ours["lattice_vectors_bohr"]
    z = [sum(change[i] / (2 * math.pi) * vectors[i][k] for i in range(3)) / u for k in range(3)]
    report(abs(z[0] + 2.2) < 0.15 and max(abs(z[1]), abs(z[2])) < 0.02,
           f"gaas: the Born charge of As from the two structures, {z[0]:.3f} (one-sided; across the displacement {z[1]:.4f}, {z[2]:.4f}); measured 2.2 in size")


def charges_of(result):
    return [(a["name"], a["charge"]) for a in result["born_charges"]["atoms"]]


def flow(d, struct, cells, mesh, epsilon, *options):
    shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
    (d / "case.struct").write_text(struct)
    run(d, "calculate", "case", "-events", "../events.jsonl", "-phonons", cells, "-born", ",".join(str(m) for m in mesh),
        *(["-epsilon", epsilon] if epsilon else []), *options)
    return json.loads((d / "case.phonons.json").read_text())


def born():
    d = work / "born" / "wienx" / "case"
    result = flow(d, GAAS, "1,1,1", (4, 4, 4), "10.9", "-init", "-numk", "200", "-red", "3", "-scf", "-ec", "0.000001", "-cc", "0.0001")
    b = result["born_charges"]
    ga, as_ = b["atoms"][0]["charge"], b["atoms"][4]["charge"]
    off = max(abs(z[i][j]) for z in (ga, as_) for i in range(3) for j in range(3) if i != j)
    same = max(abs(z[i][i] - z[0][0]) for z in (ga, as_) for i in range(3))
    report(off < 1e-6 and same < 1e-6 and abs(ga[0][0] - 2.2) < 0.15 and b["sum_rule"]["largest"] < 0.05,
           f"born: GaAs, {b['cells']} displaced cells: Z*(Ga) = {ga[0][0]:.4f}, Z*(As) = {as_[0][0]:.4f} (isotropic to {max(off, same):.0e}; measured 2.2), "
           f"mean over the atoms {b['sum_rule']['largest']:.4f}")
    transverse = result["gamma"]["frequencies"][-1]
    limit = next(l for l in result["lo_to"]["limits"] if l["towards"] == "x")["frequencies"]
    report(abs(limit[-2] - transverse) < 1e-3 and 0.3 < limit[-1] - transverse < 1.5,
           f"born: with the dielectric constant 10.9 given, the optical modes at the zone centre: transverse {transverse:.3f} THz, longitudinal {limit[-1]:.3f} THz "
           f"(measured 8.02 and 8.55; a cell of 8 atoms)")
    # (c), (d): the original on the same displaced cells
    records = [json.loads(l) for l in (d.parent / "events.jsonl").read_text().splitlines()]
    cells = [e for e in records if e.get("event") == "displacement" and e.get("kind") == "born"]
    started = {e["number"]: e for e in cells if e["state"] == "started"}
    totals, worst = {}, 0.0
    for number, event in sorted(started.items()):
        o = work / "born" / "original" / f"c{number}"
        text = (d / f"case_displacement_{number:03}.struct").read_text()
        # 200 k-points for four primitive cells: the 50 that WienX gives the displaced cell
        theirs = printed(original(o, text, (4, 4, 4), numk="50"))
        ours = ours_on(work / "born" / "ours" / f"c{number}", o, (4, 4, 4))
        against_berrypi(f"born: displaced cell {number} (files of WIEN2k)", theirs, ours)
        totals[number] = (event["atom"], event["vector_angstrom"], theirs["total"], ours["quantum_c_m2"], ours["volume_bohr3"])
    for number, (atom, vector, total, quanta, volume) in totals.items():
        back = next((n for n, t in totals.items() if t[0] == atom and all(abs(a + b) < 1e-9 for a, b in zip(t[1], vector)) and n > number), None)
        if back is None: continue
        change = reduced([a - b for a, b in zip(total, totals[back][2])], quanta)
        z = [x / C_PER_M2 * volume / (2 * vector[0] / BOHR) for x in change]
        mine = b["atoms"][atom - 1]["charge"]
        worst = max(worst, abs(z[0] - mine[0][0]))
        report(abs(z[0] - mine[0][0]) < 5e-3 and max(abs(z[1]), abs(z[2])) < 5e-3,
               f"born: atom {atom}: Z* from the polarizations of BerryPI on cycles of WIEN2k {z[0]:.4f}, WienX {mine[0][0]:.4f}")


def zno():
    o = work / "zno" / "zno"
    # the charge distance of this cell stays near 0.00015 in WIEN2k for many iterations: for the comparison on the same
    # files the convergence does not matter
    theirs = printed(original(o, ZNO, (4, 4, 3), numk="300", cc="0.001"))
    ours = ours_on(work / "zno" / "ours", o, (4, 4, 3))
    against_berrypi("zno (lattice H)", theirs, ours)
    d = work / "zno" / "wienx" / "case"
    result = flow(d, ZNO, "1,1,1", (4, 4, 3), None, "-init", "-numk", "300", "-red", "3", "-scf", "-ec", "0.000001", "-cc", "0.0005")
    b = result["born_charges"]
    zn, ox = b["atoms"][0]["charge"], b["atoms"][2]["charge"]
    off = max(abs(z[i][j]) for z in (zn, ox) for i in range(3) for j in range(3) if i != j)
    report(off < 1e-3 and abs(zn[0][0] - zn[1][1]) < 1e-3 and 1.8 < zn[0][0] < 2.4 and 1.8 < zn[2][2] < 2.4 and b["sum_rule"]["largest"] < 0.05,
           f"zno: {b['cells']} displaced cells: Z*(Zn) = {zn[0][0]:.4f} across and {zn[2][2]:.4f} along the axis, Z*(O) = {ox[0][0]:.4f} and {ox[2][2]:.4f} "
           f"(diagonal and axial to {max(off, abs(zn[0][0] - zn[1][1])):.0e}; measured 2.1 in size), mean over the atoms {b['sum_rule']['largest']:.4f}")
    report(result["lo_to"] is None and result["dielectric"] is None,
           "zno: without a dielectric constant the charges are reported and no longitudinal modes are made")


def spins():
    moved = GAAS.replace("ATOM  -2: X=0.25000000", "ATOM  -2: X=0.25500000")
    o = work / "spins" / "gaassp"
    theirs = printed(original(o, moved, (4, 4, 4), sp=True))
    ours = ours_on(work / "spins" / "ours", o, (4, 4, 4), sp=True)
    against_berrypi("gaas with two spins, As moved", theirs, ours, spins=2)


def infrared_of(d, name, mesh, epsilon, cc):
    """Phonopy once more on a finished job of the parts born and zno (a copy of it), and the checks of the infrared
    intensities that need no other program: the sum over all modes, which the eigenvectors cannot change, and with
    a dielectric constant the frequency of the longitudinal mode, which Phonopy makes on another way."""
    source = work / name / "wienx"
    if not (source / "case" / "case.phonons.json").exists():
        sys.exit(f"infrared: run the part {name} in this directory first")
    shutil.rmtree(d, ignore_errors=True); shutil.copytree(source, d)
    run(d / "case", "calculate", "case", "-events", "../events.jsonl", "-phonons", "1,1,1", "-born", ",".join(str(m) for m in mesh),
        *(["-epsilon", epsilon] if epsilon else []), "-continue", "-scf", "-ec", "0.000001", "-cc", cc)
    result = json.loads((d / "case" / "case.phonons.json").read_text())
    found = result["gamma"]["infrared"]
    masses = dict(re.findall(r"symbol: (\w+).*?mass: ([\d.]+)", (d / "case" / "phonopy_params.yaml").read_text(), re.S))
    atoms = result["born_charges"]["atoms"]
    mean = found["sum_rule_removed"]
    expected = [[0.0] * 3 for _ in range(3)]
    for atom in atoms:
        z = [[atom["charge"][i][j] - mean[i][j] for j in range(3)] for i in range(3)]
        mass = float(masses[re.sub(r"[^A-Za-z]", "", atom["name"])])
        for i in range(3):
            for j in range(3):
                expected[i][j] += sum(z[i][k] * z[j][k] for k in range(3)) / mass * result["primitive_atoms"] / len(atoms)
    total = [[sum(line["strength"][i][j] for line in found["lines"]) for j in range(3)] for i in range(3)]
    worst = max(abs(total[i][j] - expected[i][j]) for i in range(3) for j in range(3))
    report(worst < 1e-8 and result["intensities"] == {"infrared": True, "raman": False},
           f"infrared, {name}: the strengths of all modes add up to sum Z* Z*^T / M of the atoms within {worst:.0e} e^2/amu "
           f"({total[0][0]:.5f} across, {total[2][2]:.5f} along z)")
    return result, found, masses


def lst(name, result, found, epsilon, axis, towards):
    """Lyddane-Sachs-Teller for a direction with one polar mode: static over electronic dielectric constant against
    the squared ratio of the frequencies, the longitudinal one from the dipole-dipole term of Phonopy."""
    polar = [l for l in found["lines"] if not l["acoustic"] and l["strength"][axis][axis] > 1e-6]
    limit = next(l for l in result["lo_to"]["limits"] if l["towards"] == towards)["frequencies"]
    ratio = found["static_dielectric"][axis][axis] / epsilon
    squared = (limit[-1] / polar[0]["frequency"]) ** 2
    report(len(polar) == 1 and abs(ratio - squared) < 1e-4,
           f"infrared, {name}: static dielectric constant {found['static_dielectric'][axis][axis]:.3f} along {towards} with {epsilon} given; "
           f"over it {ratio:.5f}, (LO {limit[-1]:.3f} / TO {polar[0]['frequency']:.3f} THz of Phonopy)^2 = {squared:.5f}")


def infrared():
    result, found, masses = infrared_of(work / "infrared" / "gaas", "born", (4, 4, 4), "10.9", "0.0001")
    z = sum(abs(a["charge"][0][0]) for a in result["born_charges"]["atoms"]) / len(result["born_charges"]["atoms"])
    reduced_mass = 1.0 / (1.0 / float(masses["Ga"]) + 1.0 / float(masses["As"]))
    line = [l for l in found["lines"] if not l["acoustic"]]
    report(len(line) == 1 and len(line[0]["modes"]) == 3 and abs(line[0]["intensity"] - 3 * z * z / reduced_mass) < 1e-6,
           f"infrared, gaas: the three transverse modes together {line[0]['intensity']:.7f} e^2/amu, 3 Z*^2 / reduced mass = {3 * z * z / reduced_mass:.7f} "
           f"(the difference is with the acoustic modes, whose force constants do not quite cancel)")
    lst("gaas", result, found, 10.9, 0, "x")
    result, found, _ = infrared_of(work / "infrared" / "zno", "zno", (4, 4, 3), None, "0.0005")
    sets = result["gamma"]["sets"]
    silent = max(s["intensity"] for s in sets if not s["infrared"] and not s["acoustic"])
    active = min(s["intensity"] for s in sets if s["infrared"])
    report(silent < 1e-12 and active > 0.1 and "static_dielectric" not in found,
           f"infrared, zno: the modes symmetry forbids ({', '.join(s['label'] for s in sets if not s['infrared'] and not s['acoustic'])}) have at most {silent:.0e} e^2/amu, "
           + ", ".join(f"{s['label']} at {s['frequency']:.2f} THz {s['intensity']:.4f}" for s in sets if s["infrared"]) + "; no static dielectric constant without the electronic one")
    result, found, _ = infrared_of(work / "infrared" / "zno_eps", "zno", (4, 4, 3), "3.70,3.70,3.75", "0.0005")
    lst("zno", result, found, 3.70, 0, "x")
    lst("zno", result, found, 3.75, 2, "z")


for part in parts:
    {"gaas": gaas, "born": born, "zno": zno, "spins": spins, "infrared": infrared}[part]()
print("all agree" if not failed else f"{len(failed)} differences")
sys.exit(1 if failed else 0)
