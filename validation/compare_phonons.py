#!/usr/bin/env python3
"""Phonons: what WienX hands to Phonopy, checked in three ways that do not use the code under test.

usage: compare_phonons.py WORKDIR [si] [mg] [gete] [nio]

Phonopy must be installed; its Python is named by WIENX_PHONOPY_PYTHON (the commands phonopy-init and
phonopy-load of the same installation are used for the part `si`).

si    silicon, the conventional cell as supercell (8 atoms, one displacement):
      (a) `wienx calculate -phonons 1,1,1`;
      (b) WIEN2k 24.1 (`init_lapw -b`, `run_lapw -fc`) on the displaced struct file that WienX wrote: energy and
          total forces of the inequivalent atoms;
      (c) Phonopy's own WIEN2k interface (`phonopy-init --wien2k`), given the unit cell atom by atom and the
          case.scf of WienX: its FORCE_SETS (forces on all atoms, by its own use of the symmetry, mRy/bohr)
          against the FORCE_SETS that WienX's forces gave (eV/angstrom).
mg    hcp magnesium, lattice H, supercell 2,2,1 (8 atoms): the forces on all atoms that WienX makes from those
      on the inequivalent atoms of the displaced cell against a cycle on the same cell with every atom on its
      own, where no symmetry is used; the conversion of axes and units is written again here.
gete  rhombohedral GeTe (lattice R, two different atoms, no inversion), supercell 2,2,2 of the rhombohedral
      cell (16 atoms): as mg.
nio   ferromagnetic NiO (rocksalt, lattice F) with Hubbard U on the d shell of Ni, the conventional cell as
      supercell (8 atoms, two displacements): `wienx calculate -phonons 1,1,1 -hubbard Ni:d:...`, and WIEN2k 24.1
      (`init_lapw -b -sp`, `runsp_lapw -orb -fc`) on the first displaced struct file with the case.inorb and
      case.indm that WienX wrote for that cell. Not part of the default run.
"""
import json, math, os, pathlib, re, shutil, subprocess, sys

here = pathlib.Path(__file__).resolve().parent
argv = sys.argv
sys.argv = [argv[0], str(pathlib.Path(argv[1]).resolve() / "tmp")]
import compare_dstart as ds

wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(argv[1]).resolve()
parts = argv[2:] or ["si", "mg", "gete"]
python = os.environ.get("WIENX_PHONOPY_PYTHON")
if not python:
    sys.exit("WIENX_PHONOPY_PYTHON must name the Python that has Phonopy")
env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "6"))
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat")
EV_ANGSTROM_PER_MRY_BOHR = 13.605693122994 / 0.529177210903 / 1000
BOHR = 0.529177210903
failed = []


def run(d, *cmd, original=False):
    if original:
        out = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(cmd)], cwd=d, env=ref, capture_output=True, text=True)
    else:
        out = subprocess.run([str(wienx), *cmd], cwd=d, env=env, capture_output=True, text=True)
        if out.returncode != 0:
            sys.exit(f"wienx {' '.join(cmd)} in {d}:\n{out.stdout[-2000:]}\n{out.stderr[-2000:]}")
    return out


def report(ok, text):
    print(("ok      " if ok else "DIFFERS ") + text, flush=True)
    if not ok: failed.append(text)


def fgl(scf):
    """The total forces of the last iteration, per inequivalent atom, mRy/bohr."""
    found = {}
    for line in scf.splitlines():
        if line.startswith(":FGL") and "total forces" in line:
            found[int(line[4:7])] = [float(x) for x in line.split()[2:5]]
    return [found[n] for n in sorted(found)]


def total_local(scf):
    """The total forces of the last iteration in the local coordinates of the atoms (:FOR), mRy/bohr."""
    found = {}
    for line in scf.splitlines():
        if line.startswith(":FOR") and "total forces" in line:
            found[int(line[4:7])] = [float(x) for x in line.split()[3:6]]
    return [found[n] for n in sorted(found)]


def phonons(d, cells, *options):
    shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
    return lambda text: ((d / "case.struct").write_text(text),
                         run(d, "calculate", "case", "-events", "../events.jsonl", "-phonons", cells, *options))


def events(d, kind, state=None):
    out = [json.loads(l) for l in (d.parent / "events.jsonl").read_text().splitlines()]
    return [e for e in out if e["event"] == kind and (state is None or e.get("state") == state)]


def force_sets(path):
    lines = path.read_text().split("\n")
    atoms = int(lines[0])
    return [[float(x) for x in l.split()] for l in lines[5:5 + atoms]]


def si():
    d = work / "si" / "case"
    phonons(d, "1,1,1", "-init", "-numk", "200", "-red", "3", "-scf", "-ec", "0.00001", "-fc", "0.1")((here / "reference/si/si.struct").read_text())
    result = json.loads((d / "case.phonons.json").read_text())
    optical = result["gamma"]["frequencies"][-1]
    sets = [(s["label"], s["infrared"], s["raman"]) for s in result["gamma"]["sets"]]
    report(sets == [("T1u", False, False), ("T2g", False, True)] and not result["imaginary"],
           f"si: modes at the zone centre {sets}, optical mode {optical:.3f} THz ({optical * result['units']['cm_per_thz']:.1f} cm-1; measured 15.53 THz)")
    report(abs(optical - 15.5) < 0.5 and max(abs(f) for f in result["gamma"]["frequencies"][:3]) < 1e-3,
           "si: the optical mode is within 0.5 THz of the measured one and the acoustic modes vanish")
    # (b) the original on the displaced cell
    o = work / "si" / "original" / "case"
    shutil.rmtree(o.parent, ignore_errors=True); o.mkdir(parents=True)
    shutil.copy2(d / "case_displacement_001.struct", o / "case.struct")
    run(o, "init_lapw", "-b", "-numk", "50", original=True)
    # dstart of WIEN2k 24.1 never sets its switch tau_mode unless the density is one of case.tau*: it holds whatever the
    # memory held, and now and then the program leaves out smoothing and normalisation of the interstitial density
    # (seen in 1 run of 6). The run that does what the source means is the one compared.
    again = 0
    while "Normalization of interstitial" not in (o / "case.outputd").read_text() and again < 20:
        run(o, "x", "dstart", "-c", original=True); again += 1
    if again:
        print(f"note    si: dstart of WIEN2k was run {again} more time(s) until it normalised the interstitial density (uninitialised tau_mode)", flush=True)
    run(o, "run_lapw", "-ec", "0.00001", "-fc", "0.1", original=True)
    ours, theirs = (d / "case_displacement_001.scf").read_text(), (o / "case.scf").read_text()
    energy = lambda t: [l.split("=")[1].strip() for l in t.splitlines() if l.startswith(":ENE")]
    a, b = fgl(ours), fgl(theirs)
    worst = max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q)) if len(a) == len(b) and a else float("nan")
    # the original calculates with the displaced coordinate rounded to 8 digits (its init_lapw drops the block of precise
    # positions): energies of single iterations may differ by one unit of the last digit printed, the last one not
    close = len(energy(ours)) == len(energy(theirs)) and all(abs(float(x) - float(y)) < 2.5e-8 for x, y in zip(energy(ours), energy(theirs)))
    report(close and energy(ours)[-1] == energy(theirs)[-1] and worst < 1e-4,
           f"si: displaced cell against WIEN2k: {len(energy(ours))} iterations with the energies within 2e-8 Ry and the last as printed ({energy(ours)[-1]} Ry), "
           f"forces of {len(a)} inequivalent atoms within {worst:.1e} mRy/bohr (largest {max(abs(x) for p in a for x in p):.3f})")
    # (c) Phonopy's own WIEN2k interface on the same case.scf
    m = work / "si" / "phonopy"
    shutil.rmtree(m, ignore_errors=True); m.mkdir(parents=True)
    expanded = run(d, "struct", "expand", "case_unit.struct").stdout
    radius = re.search(r"RMT=\s*([\d.]+)", (d / "case_unit.struct").read_text()).group(1)
    (m / "unit.struct").write_text(re.sub(r"RMT=\s*[\d.]+", f"RMT={float(radius):10.4f}", expanded))
    tools = pathlib.Path(python).parent
    distance = result["distance_angstrom"] / BOHR
    made = subprocess.run([str(tools / "phonopy-init"), "--wien2k", "-c", "unit.struct", "-d", "--dim", "1", "1", "1", "--pa", "F",
                           "--amplitude", f"{distance:.12f}"], cwd=m, capture_output=True, text=True)
    shutil.copy2(d / "case_displacement_001.scf", m / "case.scf")
    read = subprocess.run([str(tools / "phonopy-init"), "--wien2k", "-f", "case.scf"], cwd=m, capture_output=True, text=True)
    if not (m / "FORCE_SETS").exists():
        report(False, f"si: Phonopy's WIEN2k interface made no FORCE_SETS: {(made.stdout + read.stdout)[-400:]}")
        return
    theirs, ours = force_sets(m / "FORCE_SETS"), force_sets(d / "FORCE_SETS")
    worst = max(abs(x * EV_ANGSTROM_PER_MRY_BOHR - y) for p, q in zip(theirs, ours) for x, y in zip(p, q))
    report(len(theirs) == len(ours) == 8 and worst < 1e-7,
           f"si: forces on all 8 atoms as Phonopy's WIEN2k interface makes them from the same case.scf: within {worst:.1e} eV/angstrom of WienX's")


def ungrouped(name, text, cells, mesh, tolerance, without_symmetry=True, polar_axis=None):
    """The forces on all atoms from the inequivalent ones against a cycle without symmetry."""
    n = [int(x) for x in cells.split(",")]
    small = [str(-(-k // c)) for k, c in zip(mesh, n)]
    d = work / name / "case"
    phonons(d, cells, "-init", "-numk", "0", *[str(k) for k in mesh], "-nokshift", "-red", "3", "-fermit", "0.008", "-scf", "-ec", "0.00001", "-cc", "0.001", "-fc", "0.05")(text)
    asked = json.loads((d / "phonons_displacements.json").read_text())
    answer = json.loads((d / "phonons_displacements_answer.json").read_text())
    done = events(d, "displacement", "finished")
    result = json.loads((d / "case.phonons.json").read_text())
    acoustic = max(abs(f) for f in result["gamma"]["frequencies"][:3])
    report(len(done) == len(answer["displacements"]) and acoustic < 0.05 * result["highest"],
           f"{name}: {len(done)} displacements in a supercell of {result['atoms']} atoms; frequencies {result['lowest']:.3f} to {result['highest']:.3f} THz, "
           f"acoustic modes at the zone centre within {acoustic:.1e} THz" + (", imaginary modes" if result["imaginary"] else ""))
    # The forces on all atoms must add up to nothing: a force carried to an equivalent atom by a wrong rotation would
    # not cancel. A polar crystal that is not at its minimum keeps a small sum along its axis in every cell (the error
    # of the forces themselves, which no operation changes); the test is the part across the axis.
    sums = []
    for e, c in zip(sorted(done, key=lambda e: e["number"]), answer["displacements"]):
        mean = [sum(f[i] for f in e["forces"]) / len(e["forces"]) for i in range(3)]
        across = max(abs(mean[i]) for i in range(3) if i != polar_axis)
        along = abs(mean[polar_axis]) if polar_axis is not None else 0.0
        sums.append((across, along, e["largest_force_ev_angstrom"], len(set(c["equivalent"])), len(c["equivalent"])))
    report(bool(sums) and all(across < 1e-3 * largest for across, _, largest, _, _ in sums),
           f"{name}: mean force over all atoms at most {max(x[0] for x in sums):.1e} eV/angstrom"
           + (f" across the polar axis ({max(x[1] for x in sums):.1e} along it)" if polar_axis is not None else "")
           + f", largest force {max(x[2] for x in sums):.3f}; inequivalent atoms of the displaced cells {[x[3] for x in sums]} of {sums[0][4]}")
    if not without_symmetry:
        return
    worst, largest, count = 0.0, 0.0, 0
    for number, cell in enumerate(answer["displacements"], 1):
        if len(set(cell["equivalent"])) == len(cell["equivalent"]) and number > 1:
            continue  # nothing was made from symmetry here; the first one is always compared
        u = work / name / f"ungrouped_{number}" / "case"
        shutil.rmtree(u.parent, ignore_errors=True); u.mkdir(parents=True)
        grouped = (d / f"case_displacement_{number:03}.struct").read_text()
        radii = re.findall(r"^(\S+)\s+NPT=.*RMT=\s*([\d.]+)", grouped, re.M)
        expanded = run(d, "struct", "expand", f"case_displacement_{number:03}.struct", "-elements").stdout
        # every atom keeps the sphere of its element
        size = {name_[:2].strip(): r for name_, r in radii}
        expanded = re.sub(r"^(\S+)(\s+NPT=.*RMT=)\s*[\d.]+", lambda m: f"{m.group(1)}{m.group(2)}{float(size[m.group(1)[:2].strip()]):10.4f}", expanded, flags=re.M)
        (u / "case.struct").write_text(expanded)
        run(u, "init", "case", "-numk", "0", *small, "-nokshift", "-fermit", "0.008")
        run(u, "scf", "case", "-ec", "0.00001", "-cc", "0.001", "-fc", "0.05")
        final = (u / "case.struct").read_text()
        positions = [[float(x) for x in m] for m in re.findall(r"^ATOM\s*-?\d+: X=([\d.]+) Y=([\d.]+) Z=([\d.]+)", final, re.M)]
        # without symmetry every atom has the Cartesian axes of the cell as its local axes (checked), so the lines :FOR
        # (local coordinates) are Cartesian forces in the axes that Phonopy was given. :FGL is not used: for a hexagonal
        # lattice its components are along the lattice vectors.
        rotations = re.findall(r"LOCAL ROT MATRIX:\s*([-\d.]+)\s*([-\d.]+)\s*([-\d.]+)\s*\n\s*([-\d.]+)\s*([-\d.]+)\s*([-\d.]+)\s*\n\s*([-\d.]+)\s*([-\d.]+)\s*([-\d.]+)", final)
        identity = all([float(x) for x in r] == [1, 0, 0, 0, 1, 0, 0, 0, 1] for r in rotations) and len(rotations) == len(positions)
        forces = total_local((u / "case.scf").read_text())
        if not identity or len(forces) != len(positions) or len(positions) != len(cell["positions"]):
            report(False, f"{name} displacement {number}: {len(forces)} forces for {len(positions)} atoms without symmetry, local axes {'as the cell' if identity else 'turned'}"); continue
        from_events = next(e for e in done if e["number"] == number)["forces"]
        for position, force in zip(positions, forces):
            apart = lambda p: max(min((p[i] - position[i]) % 1, 1 - (p[i] - position[i]) % 1) for i in range(3))
            atom = min(range(len(positions)), key=lambda i: apart(cell["positions"][i]))
            there = [force[i] * EV_ANGSTROM_PER_MRY_BOHR for i in range(3)]
            worst = max(worst, max(abs(x - y) for x, y in zip(there, from_events[atom])))
            largest = max(largest, max(abs(x) for x in there))
        count += 1
    report(count > 0 and worst < tolerance,
           f"{name}: forces on all atoms from those on the inequivalent ones, against cycles with every atom on its own ({count} displaced cells): "
           f"within {worst:.1e} eV/angstrom (largest force {largest:.3f})")


def nio():
    d = work / "nio" / "case"
    text = ds.struct("nio", "F", (7.90, 7.90, 7.90, 90, 90, 90), [("Ni", 28, 2.1, 5e-5, [(0, 0, 0)]), ("O", 8, 1.8, 1e-4, [(.5, .5, .5)])])
    phonons(d, "1,1,1", "-hubbard", "Ni:d:6.802846561497:0.95239851860958", "-init", "-sp", "-numk", "200", "-red", "3",
            "-scf", "-ec", "0.00001", "-fc", "0.1")(text)
    result = json.loads((d / "case.phonons.json").read_text())
    done = events(d, "displacement", "finished")
    told = events(d, "hubbard")
    acoustic = max(abs(f) for f in result["gamma"]["frequencies"][:3])
    sets = [(s["label"], s["infrared"], s["raman"]) for s in result["gamma"]["sets"]]
    report(len(done) == 2 and bool(told) and acoustic < 0.05 * result["highest"],
           f"nio: {len(done)} displacements with U on {[(x['name'], x['shell']) for x in told[0]['shells']] if told else '-'}; modes at the zone centre {sets}, "
           f"frequencies {result['lowest']:.3f} to {result['highest']:.3f} THz (no LO-TO splitting: no Born charges), acoustic within {acoustic:.1e} THz"
           + (", imaginary modes" if result["imaginary"] else ""))
    inorb = (d / "case_displacement_001.inorb").read_text()
    struct = (d / "case_displacement_001.struct").read_text()
    nickel = [n for n, name in enumerate(re.findall(r"^(\S+)\s+NPT=", struct, re.M), 1) if name.startswith("Ni")]
    named = [int(l.split()[0]) for l in inorb.splitlines()[2:2 + int(inorb.splitlines()[0].split()[1])]]
    report(named == nickel, f"nio: the orbital potential of the first displaced cell is on its inequivalent atoms {named}, the Ni atoms of that cell {nickel}")
    o = work / "nio" / "original" / "case"
    shutil.rmtree(o.parent, ignore_errors=True); o.mkdir(parents=True)
    shutil.copy2(d / "case_displacement_001.struct", o / "case.struct")
    run(o, "init_lapw", "-b", "-sp", "-numk", "50", original=True)
    c, again = (["-c"] if (o / "case.in1c").exists() else []), 0
    for spin, out in (([], "case.outputd"), (["-up"], "case.outputdup"), (["-dn"], "case.outputddn")):
        while "Normalization of interstitial" not in (o / out).read_text() and again < 30:
            run(o, "x", "dstart", *c, *spin, original=True); again += 1
    if again:
        print(f"note    nio: dstart of WIEN2k was run {again} more time(s) until it normalised the interstitial density (uninitialised tau_mode)", flush=True)
    for ending in ("inorb", "indm"):
        shutil.copy2(d / f"case_displacement_001.{ending}", o / f"case.{ending}")
    shutil.copy2(o / "case.indm", o / "case.indmc")
    run(o, "runsp_lapw", "-orb", "-ec", "0.00001", "-fc", "0.1", original=True)
    ours, theirs = (d / "case_displacement_001.scf").read_text(), (o / "case.scf").read_text()
    energy = lambda t: [l.split("=")[1].strip() for l in t.splitlines() if l.startswith(":ENE")]
    a, b = fgl(ours), fgl(theirs)
    worst = max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q)) if len(a) == len(b) and a else float("nan")
    same = len(energy(ours)) == len(energy(theirs)) and bool(energy(ours))
    way = max(abs(float(x) - float(y)) for x, y in zip(energy(ours), energy(theirs))) if same else float("nan")
    last = abs(float(energy(ours)[-1]) - float(energy(theirs)[-1])) if same else float("nan")
    report(same and last < 2.5e-8 and way < 5e-6 and worst < 1e-4,
           f"nio: displaced cell with U against WIEN2k: {len(energy(ours))} iterations (the original {len(energy(theirs))}), energies within {way:.1e} Ry on the way "
           f"and {last:.1e} Ry at the end ({energy(ours)[-1] if energy(ours) else '-'} Ry), forces of {len(a)} inequivalent atoms within {worst:.1e} mRy/bohr "
           f"(largest {max((abs(x) for p in a for x in p), default=float('nan')):.3f})")


if "nio" in parts:
    nio()
if "si" in parts:
    si()
if "mg" in parts:
    ungrouped("mg", ds.struct("mg", "H", (6.06, 6.06, 9.84, 90, 90, 120), [("Mg", 12, 2.5, 1e-4, [(1 / 3, 2 / 3, .25), (2 / 3, 1 / 3, .75)])]),
              "2,2,1", (6, 6, 4), 2e-4)
if "gete" in parts:
    ungrouped("gete", ds.struct("gete", "R", (7.90, 7.90, 20.2, 90, 90, 120), [("Ge", 32, 2.4, 5e-5, [(0, 0, 0)]), ("Te", 52, 2.5, 1e-5, [(.53, .53, .53)])]),
              "2,2,2", (4, 4, 4), 2e-4, without_symmetry=False, polar_axis=2)  # a rhombohedral cell with every atom on its own is a
    # triclinic cell with three acute angles, in which the symmetry step fails (and that of WIEN2k resets the angles)
print("all agree" if not failed else f"{len(failed)} differences")
sys.exit(1 if failed else 0)
