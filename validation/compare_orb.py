#!/usr/bin/env python3
"""LDA+U: the programs of WienX against orb, lapw1 -orb, lapw2 -orb and mixer -orb of WIEN2k.

usage: compare_orb.py WORKDIR [prepare|orb ...] [-cases a,b]

prepare  for every case: `wienx init -sp`, case.inorb and case.indm, then four iterations of
         `runsp_lapw -orb` of the original, one at a time; after each the files of the case are kept in
         WORKDIR/CASE/iter_N (the first iteration runs without orbital potential and makes the first
         density matrix).
orb      `wienx orb -up|-dn` on the density matrices that the original's orb read in iterations 2 to 4:
         case.vorbup/dn and case.scforbup/dn against the original's.
forces   three cases of their own, in which the atom with U has a free coordinate (a polar NiO cell, wurtzite
         CoO, a polar GdN cell): `runsp_lapw -orb -fc` of the original and `wienx scf -orb -fc` from the same
         start: iterations, energies and total forces, which contain the term of the orbital potential.
difference  for CoO and GdN: the force on the atom with U against the slope of the total energy, with U and
         without, in WienX alone.

JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import os, pathlib, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

here = pathlib.Path(__file__).resolve().parent
argv = sys.argv
sys.argv = [argv[0], str(pathlib.Path(argv[1]).resolve() / "tmp")]
import compare_dstart as ds

wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(argv[1]).resolve()
args = argv[2:]
env = dict(os.environ, OMP_NUM_THREADS="2")
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat")
ITERATIONS = 4

# name: (lattice, cell, sites, moments, k-points, [(atom, l, U, J)], nsic)
CASES = {
    "ni_fll": ("F", (6.65, 6.65, 6.65, 90, 90, 90), [("Ni", 28, 2.2, 5e-5, [(0, 0, 0)])], None, 200, [(1, 2, 0.50, 0.07)], 1),
    "ni_amf": ("F", (6.65, 6.65, 6.65, 90, 90, 90), [("Ni", 28, 2.2, 5e-5, [(0, 0, 0)])], None, 200, [(1, 2, 0.50, 0.07)], 0),
    "nio_afm": ("R", (5.5762, 5.5762, 27.3175, 90, 90, 120),
                [("Ni1", 28, 2.0, 5e-5, [(0, 0, 0)]), ("Ni2", 28, 2.0, 5e-5, [(.5, .5, .5)]), ("O", 8, 1.7, 1e-4, [(.25, .25, .25), (.75, .75, .75)])],
                "udn", 100, [(1, 2, 0.52, 0.07), (2, 2, 0.52, 0.07)], 1),
    "mns_zb": ("F", (10.6, 10.6, 10.6, 90, 90, 90), [("Mn", 25, 2.2, 5e-5, [(0, 0, 0)]), ("S", 16, 1.9, 1e-4, [(.25, .25, .25)])],
               None, 100, [(1, 2, 0.40, 0.06)], 2),
    # two equivalent atoms that the symmetry turns into each other
    "co_hcp": ("H", (4.74, 4.74, 7.69, 90, 90, 120), [("Co", 27, 2.2, 5e-5, [(1 / 3, 2 / 3, .25), (2 / 3, 1 / 3, .75)])],
               None, 100, [(1, 2, 0.30, 0.06)], 1),
    # an f shell
    "gdn": ("F", (9.4, 9.4, 9.4, 90, 90, 90), [("Gd", 64, 2.5, 1e-5, [(0, 0, 0)]), ("N", 7, 1.9, 1e-4, [(.5, .5, .5)])],
            None, 100, [(1, 3, 0.50, 0.05)], 1),
}
cases = list(CASES)
if "-cases" in args:
    i = args.index("-cases"); cases = args[i + 1].split(","); del args[i:i + 2]
parts = args or ["prepare", "orb"]
failed = []


def run(d, *cmd, original=False, check=True):
    if original:
        out = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(cmd)], cwd=d, env=ref, capture_output=True, text=True)
    else:
        out = subprocess.run([wienx, *cmd], cwd=d, env=env, capture_output=True, text=True)
    if check and out.returncode != 0:
        raise RuntimeError(f"{d}: {' '.join(map(str, cmd))}\n{out.stdout[-3000:]}{out.stderr[-3000:]}")
    return out


def inputs(d, shells, nsic):
    atoms = sorted({a for a, *_ in shells})
    ls = {a: [l for b, l, *_ in shells if b == a] for a in atoms}
    lines = [f"  1 {len(atoms):2d}  0                     nmod, natorb, ipr", "PRATT  1.0                    BROYD/PRATT, mixing"]
    lines += [f"  {a} {len(ls[a])} {' '.join(map(str, ls[a]))}                          iatom nlorb, lorb" for a in atoms]
    lines += [f"  {nsic}                              nsic 0..AMF, 1..SIC, 2..HFM"]
    lines += [f"   {u:.2f} {j:.2f}        U J (Ry)" for a in atoms for b, l, u, j in shells if b == a]
    (d / "case.inorb").write_text("\n".join(lines) + "\n")
    lines = ["-12.                      Emin cutoff energy", f" {len(atoms)}                       number of atoms for which density matrix is calculated"]
    lines += [f" {a}  {len(ls[a])}  {' '.join(map(str, ls[a]))}      index of atom, number of L's, L1" for a in atoms]
    lines += [" 0 0           r-index, (l,s)index"]
    for name in ("case.indm", "case.indmc"): (d / name).write_text("\n".join(lines) + "\n")


def prepare(name):
    lattice, cell, sites, moments, numk, shells, nsic = CASES[name]
    d = work / name / "case"
    if (work / name / f"iter_{ITERATIONS}").exists(): return f"{name}: kept"
    shutil.rmtree(work / name, ignore_errors=True); d.mkdir(parents=True)
    (d / "case.struct").write_text(ds.struct(name, lattice, cell, sites))
    run(d, "init", "case", "-sp", "-numk", str(numk), *(["-moments", moments] if moments else []))
    inputs(d, shells, nsic)
    for n in range(1, ITERATIONS + 1):
        out = run(d, "runsp_lapw", "-orb", "-i", "1", *(["-NI"] if n > 1 else []), original=True, check=False)
        (work / name / f"iter_{n}.log").write_text(out.stdout + out.stderr)
        errors = [f.name for f in d.glob("*.error") if f.stat().st_size > 0]
        if errors: raise RuntimeError(f"{name}: iteration {n}: {errors}\n{out.stdout[-2000:]}")
        keep = work / name / f"iter_{n}"
        keep.mkdir()
        for f in d.iterdir():
            if f.is_file() and not f.name.startswith("case.vector") and f.stat().st_size < 50_000_000: shutil.copy2(f, keep / f.name)
    return f"{name}: {ITERATIONS} iterations of the original"


def numbers(text): return [float(x) for x in re.findall(r"-?\d+\.\d+(?:[EeDd][-+]?\d+)?", text)]


def orb(name):
    out, worst_v, worst_e, files = [], 0.0, 0.0, 0
    for n in range(2, ITERATIONS + 1):
        before, theirs = work / name / f"iter_{n - 1}", work / name / f"iter_{n}"
        d = work / name / f"orb_{n}" / "case"
        shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
        for f in ("case.struct", "case.inorb", "case.dmatup", "case.dmatdn"): shutil.copy2(before / f, d / f)
        for spin in ("up", "dn"):
            run(d, "orb", "case", f"-{spin}")
            for ending in (f"vorb{spin}", f"scforb{spin}"):
                a, b = (d / f"case.{ending}").read_text(), (theirs / f"case.{ending}").read_text()
                files += 1
                if a == b: continue
                la, lb = a.splitlines(), b.splitlines()
                same_words = len(la) == len(lb) and all(re.sub(r"-?\d+\.\d+(E[-+]\d+)?", "#", x) == re.sub(r"-?\d+\.\d+(E[-+]\d+)?", "#", y) for x, y in zip(la, lb))
                na, nb = numbers(a), numbers(b)
                if not same_words or len(na) != len(nb):
                    out.append(f"DIFFERS {name} iteration {n} case.{ending}: not the same lines"); continue
                diff = max(abs(x - y) for x, y in zip(na, nb))
                if ending.startswith("vorb"): worst_v = max(worst_v, diff)
                else: worst_e = max(worst_e, diff)
    ok = not out and worst_v < 5e-13 and worst_e < 1.5e-8
    out.append(f"{'ok     ' if ok else 'DIFFERS'} {name}: {files} files of orb; largest difference {worst_v:.1e} Ry in case.vorb*, {worst_e:.1e} in case.scforb*")
    return "\n".join(out)


def lapw1(name):
    """lapw1 -orb of every iteration on the potentials of the original: eigenvalues and case.scf1."""
    out, worst, count, files = [], 0.0, 0, 0
    for n in range(1, ITERATIONS + 1):
        theirs = work / name / f"iter_{n}"
        d = work / name / f"lapw1_{n}" / "case"
        shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
        complex_ = (theirs / "case.in1c").exists()
        for f in ("case.struct", "case.klist"): shutil.copy2(theirs / f, d / f)
        if n == 1:
            # the struct file as it was when the cycle began: the mixer of the first iteration appends the block
            # of precise positions (1/3 to 15 digits, not 8), which lapw1 of that iteration did not have
            text = (d / "case.struct").read_text()
            (d / "case.struct").write_text(text.split("Precise positions")[0])
        # case.in1 as it was when the iteration began: the cycle writes the new Fermi energy into it afterwards
        in1 = "case.in1c" if complex_ else "case.in1"
        shutil.copy2(work / name / f"iter_{n - 1}" / in1 if n > 1 else theirs / "case.in1_st", d / in1)
        for spin in ("up", "dn"):
            for ending in (f"vsp{spin}", f"vns{spin}", f"vorb{spin}"):
                if (theirs / f"case.{ending}").exists(): shutil.copy2(theirs / f"case.{ending}", d / f"case.{ending}")
            run(d, "lapw1", "case", f"-{spin}", "-orb", *(["-c"] if complex_ else []))
            a, b = (d / f"case.energy{spin}").read_text().splitlines(), (theirs / f"case.energy{spin}").read_text().splitlines()
            files += 1
            if len(a) != len(b):
                out.append(f"DIFFERS {name} iteration {n} case.energy{spin}: {len(a)} lines, the original has {len(b)}"); continue
            for x, y in zip(a, b):
                if x == y: continue
                wx, wy = x.split(), y.split()
                if len(wx) == 2 and len(wy) == 2 and wx[0] == wy[0]:
                    worst = max(worst, abs(float(wx[1].replace("D", "E")) - float(wy[1].replace("D", "E")))); count += 1
                else:
                    out.append(f"DIFFERS {name} iteration {n} case.energy{spin}: {x!r} / {y!r}"); break
            pick = lambda t: [l for l in t.splitlines() if "added for atom type" in l]
            if pick((d / f"case.scf1{spin}").read_text()) != pick((theirs / f"case.scf1{spin}").read_text()):
                out.append(f"DIFFERS {name} iteration {n} case.scf1{spin}: lines of the orbital potential")
    ok = not out and worst < 2e-9
    out.append(f"{'ok     ' if ok else 'DIFFERS'} {name}: {files} files case.energy*; {count} eigenvalues differ in the digits written, at most {worst:.1e} Ry")
    return "\n".join(out)


def lapw2(name):
    """lapw2 -orb on the states of the part lapw1: the density matrices before mixing, and their lines in case.scf2."""
    out, worst, files = [], 0.0, 0
    for n in range(1, ITERATIONS + 1):
        theirs = work / name / f"iter_{n}"
        d = work / name / f"lapw1_{n}" / "case"
        if not (d / "case.vectorup").exists():
            out.append(f"DIFFERS {name} iteration {n}: run the part lapw1 first"); continue
        complex_ = (theirs / "case.in1c").exists()
        for f in ("case.in2c" if complex_ else "case.in2", "case.kgen", "case.indmc" if complex_ else "case.indm"):
            shutil.copy2(theirs / f, d / f)
        for spin in ("up", "dn"):
            run(d, "lapw2", "case", f"-{spin}", "-orb", *(["-c"] if complex_ else []))
            a, b = (d / f"case.dmat{spin}").read_text(), (theirs / f"case.dmat{spin}_unmixed").read_text()
            files += 1
            words = lambda t: [re.sub(r"[- ]\d\.\d{12}E[-+]\d\d", "#", l) for l in t.splitlines()]
            na, nb = [float(x) for x in re.findall(r"-?\d\.\d{12}E[-+]\d\d", a)], [float(x) for x in re.findall(r"-?\d\.\d{12}E[-+]\d\d", b)]
            if words(a) != words(b) or len(na) != len(nb):
                out.append(f"DIFFERS {name} iteration {n} case.dmat{spin}: not the same lines"); continue
            worst = max(worst, max(abs(x - y) for x, y in zip(na, nb)))
            def block(t):
                lines, keep, got = t.splitlines(), 0, []
                for l in lines:
                    if l.startswith(" Density matrix      block"): keep = 1 + 2 * (2 * int(l.split("L=")[1]) + 1) + 1
                    if keep: got.append(l.replace("-0.00000", " 0.00000")); keep -= 1
                return got
            if block((d / f"case.scf2{spin}").read_text()) != block((theirs / f"case.scf2{spin}").read_text()) or not block((d / f"case.scf2{spin}").read_text()):
                out.append(f"DIFFERS {name} iteration {n} case.scf2{spin}: lines of the density matrix")
    ok = not out and worst < 1e-10
    out.append(f"{'ok     ' if ok else 'DIFFERS'} {name}: {files} files case.dmat*; largest difference {worst:.1e}")
    return "\n".join(out)


FLOAT = r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+)?"

def mixer(name):
    """mixer -orb of every iteration on the files the original's mixer had: the mixed density matrices and
    densities, and the lines of case.scfm."""
    out, worst_m, worst_d, worst_e, lines, files = [], 0.0, 0.0, 0.0, 0, 0
    for n in range(1, ITERATIONS + 1):
        theirs, before = work / name / f"iter_{n}", work / name / f"iter_{n - 1}"
        d = work / name / f"mixer_{n}" / "case"
        shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
        complex_ = (theirs / "case.in1c").exists()
        in1 = "case.in1c" if complex_ else "case.in1"
        shutil.copy2(before / in1 if n > 1 else theirs / "case.in1_st", d / in1)
        for f in ("struct", "inm", "inc", "incup", "incdn", "clmvalup", "clmvaldn", "clmcorup", "clmcordn", "clmscup", "clmscdn",
                  "clmup_old", "clmdn_old", "dmatup_old", "dmatdn_old"):
            if (theirs / f"case.{f}").exists(): shutil.copy2(theirs / f"case.{f}", d / f"case.{f}")
        for spin in ("up", "dn"): shutil.copy2(theirs / f"case.dmat{spin}_unmixed", d / f"case.dmat{spin}")
        if n > 1:
            for f in before.glob("case.broyd*"): shutil.copy2(f, d / f.name)
        # case.scf as it was when the mixer began: without the lines the mixer added afterwards
        scf, scfm = (theirs / "case.scf").read_text(), (theirs / "case.scfm").read_text()
        cut = scf.rfind(scfm)
        if cut < 0:
            out.append(f"DIFFERS {name} iteration {n}: case.scf does not end with case.scfm"); continue
        (d / "case.scf").write_text(scf[:cut])
        run(d, "mixer", "case", "-orb")
        for spin in ("up", "dn"):
            a, b = (d / f"case.dmat{spin}").read_text(), (theirs / f"case.dmat{spin}").read_text()
            files += 1
            na, nb = [float(x) for x in re.findall(FLOAT, a)], [float(x) for x in re.findall(FLOAT, b)]
            if len(na) != len(nb) or len(a.splitlines()) != len(b.splitlines()):
                out.append(f"DIFFERS {name} iteration {n} case.dmat{spin}: not the same lines"); continue
            worst_m = max(worst_m, max(abs(x - y) for x, y in zip(na, nb)))
        for f in ("clmsum", "clmup", "clmdn"):
            a, b = (d / f"case.{f}").read_text(), (theirs / f"case.{f}").read_text()
            na, nb = [float(x.replace("D", "E")) for x in re.findall(FLOAT, a)], [float(x.replace("D", "E")) for x in re.findall(FLOAT, b)]
            if len(na) != len(nb):
                out.append(f"DIFFERS {name} iteration {n} case.{f}: not the same numbers"); continue
            worst_d = max(worst_d, max(abs(x - y) / max(1.0, abs(y)) for x, y in zip(na, nb)))
        # the first line of case.in1 as the script of the original leaves it after lapw2 is not in the snapshots:
        # what the mixer says about the Fermi energy it finds there is left out
        # (a rescaling by 1.00000000 is shown or not within rounding; empty lines are not compared)
        skip = lambda t: [l for l in t.splitlines() if "efermi" not in l and l.strip() and l != ":VSNew: Total Rescaling   1.00000000"]
        a, b = skip((d / "case.scfm").read_text()), skip(scfm)
        if len(a) != len(b):
            out.append(f"DIFFERS {name} iteration {n} case.scfm: {len(a)} lines, the original has {len(b)}")
            for x, y in zip(a, b):
                if re.sub(FLOAT, "#", x) != re.sub(FLOAT, "#", y): out.append(f"        {x!r}\n        {y!r}"); break
            continue
        for x, y in zip(a, b):
            lines += 1
            if x == y: continue
            nx, ny = [float(v) for v in re.findall(FLOAT, x)], [float(v) for v in re.findall(FLOAT, y)]
            # the sign of a singular vector is free; the search for the damping ends within rounding
            if x.startswith(":SING"): nx, ny = [abs(v) for v in nx], [abs(v) for v in ny]
            if x.startswith(":DTRUS") and len(nx) == len(ny) == 3:
                nx, ny = [nx[0], nx[2]], [ny[0], ny[2]]
                x, y = re.sub(r"Iterations +\d+", "", x), re.sub(r"Iterations +\d+", "", y)
            if re.sub(FLOAT, "#", x).split() != re.sub(FLOAT, "#", y).split() or len(nx) != len(ny):
                out.append(f"DIFFERS {name} iteration {n} case.scfm:\n        {x!r}\n        {y!r}"); continue
            diff = max(abs(p - q) / max(1.0, abs(q)) for p, q in zip(nx, ny))
            if x.startswith(":ENE"): worst_e = max(worst_e, max(abs(p - q) for p, q in zip(nx, ny)))
            if diff > 2e-3: out.append(f"DIFFERS {name} iteration {n} case.scfm ({diff:.1e}):\n        {x!r}\n        {y!r}")
    ok = not out and worst_m < 1e-9 and worst_d < 1e-9 and worst_e < 2e-8
    out.append(f"{'ok     ' if ok else 'DIFFERS'} {name}: {files} files case.dmat* mixed within {worst_m:.1e}, densities within {worst_d:.1e} (relative), "
               f"{lines} lines of case.scfm, :ENE within {worst_e:.1e} Ry")
    return "\n".join(out)


def cycle(name):
    """The whole cycle, wienx scf -orb, from the same start as the original: energies, charge distances, the
    energies of the orbital potential and the last density matrices."""
    lattice, cell, sites, moments, numk, shells, nsic = CASES[name]
    d = work / name / "cycle" / "case"
    shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
    (d / "case.struct").write_text(ds.struct(name, lattice, cell, sites))
    run(d, "init", "case", "-sp", "-numk", str(numk), *(["-moments", moments] if moments else []))
    inputs(d, shells, nsic)
    run(d, "scf", "case", "-orb", "-ec", "0.000000001", "-i", str(ITERATIONS), check=False)
    theirs = work / name / f"iter_{ITERATIONS}"
    ours, ref_scf = (d / "case.scf").read_text(), (theirs / "case.scf").read_text()
    out, worst = [], {}
    for label, tolerance in ((":ENE", 2e-7), (":DIS", 2e-6), (":EORB", 2e-7), (":MMTOT", 2e-5), (":FER", 2e-7)):
        pick = lambda t: [float(re.findall(FLOAT, l.split(":", 2)[2])[-1]) for l in t.splitlines() if l.startswith(label)]
        a, b = pick(ours), pick(ref_scf)
        if len(a) != len(b) or not a:
            out.append(f"DIFFERS {name}: {len(a)} lines {label}, the original has {len(b)}"); continue
        worst[label] = max(abs(x - y) for x, y in zip(a, b))
        if worst[label] > tolerance: out.append(f"DIFFERS {name}: {label} differs by {worst[label]:.1e}: {a} / {b}")
    matrices = 0.0
    for spin in ("up", "dn"):
        na, nb = [[float(x) for x in re.findall(FLOAT, (q / f"case.dmat{spin}").read_text())] for q in (d, theirs)]
        if len(na) != len(nb): out.append(f"DIFFERS {name}: case.dmat{spin} has other lines"); continue
        matrices = max(matrices, max(abs(x - y) for x, y in zip(na, nb)))
    if matrices > 1e-6: out.append(f"DIFFERS {name}: the density matrices after the last iteration differ by {matrices:.1e}")
    energies = [l.split("=")[1].strip() for l in ours.splitlines() if l.startswith(":ENE")]
    out.append(f"{'ok     ' if not out else 'DIFFERS'} {name}: {ITERATIONS} iterations; largest differences "
               + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()) + f", density matrices {matrices:.1e}; last energy {energies[-1] if energies else '-'} Ry")
    return "\n".join(out)


# Forces with an orbital potential: structures made up so that the atom with U has a free coordinate.
FORCE_CASES = {
    # one Ni and one O in a tetragonal cell, both free along z; no inversion
    "nio_polar": ("P", (5.0, 5.0, 5.2, 90, 90, 90), [("Ni", 28, 2.0, 5e-5, [(0, 0, 0.02)]), ("O", 8, 1.7, 1e-4, [(.5, .5, .5)])],
                  None, 200, [(1, 2, 0.50, 0.07)], 1),
    # wurtzite: two equivalent Co atoms that a screw axis turns into each other
    "coo_wurtzite": ("H", (6.1, 6.1, 9.9, 90, 90, 120),
                     [("Co", 27, 1.9, 5e-5, [(1 / 3, 2 / 3, 0), (2 / 3, 1 / 3, .5)]), ("O", 8, 1.6, 1e-4, [(1 / 3, 2 / 3, .365), (2 / 3, 1 / 3, .865)])],
                     None, 100, [(1, 2, 0.40, 0.06)], 0),
    # an f shell
    "gdn_polar": ("P", (5.6, 5.6, 5.8, 90, 90, 90), [("Gd", 64, 2.5, 1e-5, [(0, 0, 0.02)]), ("N", 7, 1.8, 1e-4, [(.5, .5, .5)])],
                  None, 100, [(1, 3, 0.50, 0.05)], 1),
}
CYCLE = ("-orb", "-ec", "0.00001", "-fc", "0.5", "-i", "40")


def start(d, name, sites=None):
    lattice, cell, given, moments, numk, shells, nsic = FORCE_CASES[name]
    shutil.rmtree(d.parent, ignore_errors=True); d.mkdir(parents=True)
    (d / "case.struct").write_text(ds.struct("forces with U", lattice, cell, sites or given))
    run(d, "init", "case", "-sp", "-numk", str(numk), *(["-moments", moments] if moments else []))
    inputs(d, shells, nsic)


def total(scf, label):
    """The lines of the last iteration with total forces, as numbers."""
    found = {}
    for line in scf.splitlines():
        if line.startswith(label) and "total forces" in line:
            found[line[:7]] = [float(x) for x in re.findall(FLOAT, line.split(":", 2)[2])[1:]]
    return [found[k] for k in sorted(found)]


def forces(name):
    """runsp_lapw -orb -fc of the original and wienx scf -orb -fc from the same start: the iterations, the energies
    and the total forces, which contain the term of the orbital potential (forb of lapw2)."""
    ours, theirs = work / name / "forces_wienx" / "case", work / name / "forces_original" / "case"
    start(ours, name); start(theirs, name)
    run(ours, "scf", "case", *CYCLE, check=False)
    run(theirs, "runsp_lapw", *CYCLE, original=True, check=False)
    a, b = (ours / "case.scf").read_text(), (theirs / "case.scf").read_text()
    energy = lambda t: [l.split("=")[1].strip() for l in t.splitlines() if l.startswith(":ENE")]
    out, way = [], float("nan")
    if len(energy(a)) != len(energy(b)) or not energy(a):
        out.append(f"DIFFERS {name}: {len(energy(a))} iterations, the original {len(energy(b))}")
    else:
        way = max(abs(float(x) - float(y)) for x, y in zip(energy(a), energy(b)))
        last = abs(float(energy(a)[-1]) - float(energy(b)[-1]))
        if last > 2.5e-8 or way > 5e-6: out.append(f"DIFFERS {name}: energies differ by {way:.1e} Ry on the way and {last:.1e} Ry at the end")
    fa, fb = total(a, ":FGL"), total(b, ":FGL")
    if len(fa) != len(fb) or not fa:
        out.append(f"DIFFERS {name}: {len(fa)} lines of total forces, the original has {len(fb)}")
        worst = largest = float("nan")
    else:
        worst = max(abs(x - y) for p, q in zip(fa, fb) for x, y in zip(p, q))
        largest = max(abs(x) for p in fb for x in p)
        if worst > 1e-4: out.append(f"DIFFERS {name}: total forces differ by {worst:.1e} mRy/bohr: {fa} / {fb}")
    # the term of the orbital potential is there: the original says so, and its part of the valence force is not zero
    said = "Forces for LDA+U activated" in "".join((theirs / f"case.output2{s}").read_text() for s in ("up", "dn") if (theirs / f"case.output2{s}").exists())
    orbital = [float(x) for f in ("case.output2up", "case.output2dn") if (theirs / f).exists()
               for l in (theirs / f).read_text().splitlines() if "+ ORB" in l for x in re.findall(FLOAT, l)[3:]]
    out.append(f"{'ok     ' if not out else 'DIFFERS'} {name}: {len(energy(a))} iterations as the original, energies within {way:.1e} Ry on the way and the last as close as printed ({energy(a)[-1] if energy(a) else '-'} Ry); "
               f"total forces within {worst:.1e} mRy/bohr (largest {largest:.3f}); the original {'activated' if said else 'did NOT activate'} "
               f"the force of the orbital potential, its largest component {max(map(abs, orbital), default=0) * 1000:.3f} mRy/bohr")
    return "\n".join(out)


def slope(name, hubbard):
    """The total force on the atom with U, and what the total energy gives for it when that atom (all atoms
    equivalent to it, in the same direction) is moved along z."""
    lattice, cell, sites, moments, numk, shells, nsic = FORCE_CASES[name]
    step, energies, force = 0.004, [], []
    for sign in (-1, 0, 1):
        moved = [(n, z, r, r0, [(x, y, w + sign * step) for x, y, w in p]) if i == 0 else (n, z, r, r0, p) for i, (n, z, r, r0, p) in enumerate(sites)]
        d = work / name / f"{'difference' if hubbard else 'plain'}_{sign}" / "case"
        start(d, name, moved)
        run(d, "scf", "case", *(["-orb"] if hubbard else []), "-ec", "0.000001", "-cc", "0.0001", "-fc", "0.1", "-i", "60", check=False)
        scf = (d / "case.scf").read_text()
        energies.append(float([l for l in scf.splitlines() if l.startswith(":ENE")][-1].split("=")[1]))
        if sign == 0: force = total(scf, ":FGL")
    return force[0][2], -(energies[2] - energies[0]) / (2 * step * cell[2] * len(sites[0][4])) * 1000, sum(f[2] for f in force)


def difference(name):
    """Is the force with U as consistent with the total energy as the force without U? In these small cells of
    metals, with the tetrahedron method and the basis that init chooses, force and slope of the energy differ by
    some tenths of a mRy/bohr already without U (the forces on the two kinds of atoms do not cancel either): the
    test is that U adds less than 0.1 mRy/bohr to that. The polar NiO cell is left out, where the difference
    without U changes by 1 mRy/bohr with the size of the basis."""
    if name == "nio_polar": return f"note    {name}: not used for this comparison"
    (fu, su, _), (fp, sp, rest) = slope(name, True), slope(name, False)
    ok = abs((fu - su) - (fp - sp)) < 0.1
    return (f"{'ok     ' if ok else 'DIFFERS'} {name}: force on the atom with U along z {fu:.3f} mRy/bohr, from the energies of the atom moved "
            f"{su:.3f}: they differ by {fu - su:+.3f}; without U {fp:.3f} and {sp:.3f}, differing by {fp - sp:+.3f} "
            f"(sum of the forces on the two kinds of atoms without U {rest:+.3f})")


FORCE_PARTS = {"forces": forces, "difference": difference}
for part in parts:
    if part in FORCE_PARTS:
        chosen = [c for c in cases if c in FORCE_CASES] or list(FORCE_CASES)
        with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
            for line in pool.map(FORCE_PARTS[part], chosen):
                print(line, flush=True)
                if "DIFFERS" in line: failed.append(line)
        continue
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for line in pool.map({"prepare": prepare, "orb": orb, "lapw1": lapw1, "lapw2": lapw2, "mixer": mixer, "cycle": cycle}[part], cases):
            print(line, flush=True)
            if "DIFFERS" in line: failed.append(line)
print("all agree" if not failed else f"{len(failed)} differences")
sys.exit(1 if failed else 0)
