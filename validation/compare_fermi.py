#!/usr/bin/env python3
"""Compare the Fermi-energy part of `wienx lapw2` with the original lapw2: compare_fermi.py WORKDIR [NAME-FILTER]

Cases: the reference cases, real crystals of every lattice type and synthetic structures, prepared as in
compare_dstart.py; potential from `wienx dstart` and `wienx lapw0`, k-points and tetrahedra from `wienx kgen`
(meshes of different sizes, some shifted), eigenvalues from `wienx lapw1` with R-MT*K-MAX lowered so that the
matrices stay small. All of these are compared with the original separately; here both programs read the same files.

For every case the input is varied: number of electrons (as it is, one less, fractions more or less, so that there
are insulators and metals with the Fermi energy at different places in the bands), the method (TETRA, TEMP, TEMPS),
the number after it (for TETRA with and without Blöchl's correction and different tolerances for degenerate states;
for TEMP and TEMPS broadenings from 0.0005 to 0.03 Ry, none, one with digits before the point and one out of
range, which both programs replace), and the parameters of the energy that separates semicore from valence states.
The original runs in its mode FERMI, which stops after the weights.

  case.weight   identical byte for byte: Fermi energy, separation energy, and for every state its energy and
                its weight, all with 17 digits
  case.scf2     identical byte for byte: gap or broadening, entropy and chemical potential, ranges and occupation
                of the bands, :NOE, :FER, :GMA

Cases that both programs refuse are listed with the reason (semicore bands wider than 0.3 Ry, for example).
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_atpar as ap
import compare_coors as cc
import compare_hs as hs

work, here, new = ds.work, ds.here, ds.new
only = sys.argv[2] if len(sys.argv) > 2 else ""
LARGEST = 130
MESHES = [["-n", "200"], ["-n", "64", "-shift"], ["-n", "500"], ["-n", "120", "-shift"], ["-n", "30"]]
# (change of the number of electrons, method, number after it, ESEPERMIN, ESEPER0, iqtlsave)
VARIANTS = [(0.0, "TETRA", 0.0, 0.5, 0.05, 1), (-1.0, "TETRA", 0.0, 0.5, 0.05, 1), (0.37, "TETRA", 0.0, 0.5, 0.05, 1),
            (-0.5, "TETRA", 101.0, 0.5, 0.05, 1), (0.0, "TETRA", -0.003, 0.5, 0.05, 1), (1.3, "TETRA", 0.004, 0.5, 0.05, 1),
            (-2.6, "TETRA", 0.0, 0.2, 0.01, 0), (0.0, "TETRA", 0.0, 0.05, 0.001, 0), (-0.01, "TETRA", -100.5, 1.0, 0.2, 0),
            (2.0, "TETRA", 0.0, 0.5, 0.05, 0),
            (0.0, "TEMP", 0.002, 0.5, 0.05, 1), (-1.0, "TEMP", 0.0, 0.5, 0.05, 1), (0.37, "TEMPS", 0.0018, 0.5, 0.05, 1),
            (-0.5, "TEMP", 0.02, 0.5, 0.05, 1), (1.3, "TEMPS", 0.0005, 0.2, 0.01, 0), (-2.6, "TEMP", 3.004, 0.5, 0.05, 0),
            (0.0, "TEMPS", 0.03, 0.05, 0.001, 0), (-0.01, "TEMP", 0.5, 1.0, 0.2, 0), (2.0, "TEMP", 0.001, 0.5, 0.05, 0)]
UNITS = [(2, "nsh", "unknown", "unformatted", -1), (3, "in1", "unknown", "formatted", 0), (4, "inso", "unknown", "formatted", -1),
         (5, "in2", "old", "formatted", 0), (6, "output2", "unknown", "formatted", 0), (7, "vorb", "unknown", "formatted", 0),
         (8, "clmval", "unknown", "formatted", 0), (10, "vector", "unknown", "unformatted", 0), (13, "recprlist", "unknown", "unformatted", 9000),
         (14, "kgen", "unknown", "formatted", -1), (16, "qtl", "unknown", "formatted", 0), (17, "weightaver", "unknown", "formatted", 0),
         (18, "vsp", "old", "formatted", -1), (19, "vns", "unknown", "formatted", -1), (20, "struct", "old", "formatted", -1),
         (21, "scf2", "unknown", "formatted", 0), (922, "rotlm", "unknown", "formatted", 0), (23, "radwf", "unknown", "formatted", 0),
         (26, "weight", "unknown", "formatted", 0), (27, "weightdn", "unknown", "formatted", 0), (29, "energydum", "unknown", "formatted", 0),
         (30, "energy", "unknown", "formatted", 0), (32, "qdmft", "unknown", "formatted", 0), (34, "oubwin", "unknown", "formatted", 0),
         (231, "dmftsym", "unknown", "formatted", 0)]

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem
    ap.variant(d, options)
    problem = ap.potential(d)
    if problem: return job, problem
    complex_ = not hs.inversion(f"{d}/a.struct")
    code, out = ds.run([new, "kgen", "a", *MESHES[n % len(MESHES)]], d)
    if code: return job, "kgen: " + out.strip()[-200:]
    points = len(open(f"{d}/a.klist").read().splitlines()) - 1
    # Keep the matrices small: lower R-MT*K-MAX until the first k-point has at most LARGEST plane waves.
    for attempt in range(6):
        r = subprocess.run([cc.dump, "a"], cwd=d, env=ds.env, capture_output=True, text=True)
        nv = next((int(l.split()[1]) for l in r.stdout.splitlines() if l.startswith("K ")), 0)
        if nv <= LARGEST: break
        in1 = open(f"{d}/a.in1").read().splitlines()
        in1[1] = f"{max(float(in1[1][:6]) * (0.9 * LARGEST / nv) ** (1 / 3), 1.0):6.2f}" + in1[1][6:]
        ds.put(d, "a.in1", "\n".join(in1) + "\n")
    shutil.copy(f"{d}/a.in1", f"{d}/a.in1c")
    code, out = ds.run([new, "lapw1", "a"] + ["-c"] * complex_, d)
    if code: return job, None, "lapw1 refuses: " + out.strip()[-120:]
    ds.put(d, "lapw2.def", "".join(f"{u:2d},'a.{e}','{s}','{f}',{r}\n" for u, e, s, f, r in UNITS))
    if not os.path.exists(f"{d}/a.in2"): shutil.copy(f"{d}/a.in2c", f"{d}/a.in2")
    in2 = open(f"{d}/a.in2").read().splitlines()
    t = in2[1].split(); emin, electrons = float(t[0]), float(t[1])
    states, refused, lines = 0, [], 0
    for v, (change, method, value, below, gap, check) in enumerate(VARIANTS):
        if electrons + change <= 0.5: continue
        in2[0] = "FERMI           (TOT,FOR,STR,STRF,QTL,EFG,FERMI)"
        in2[1] = f"{emin:8.2f}{electrons + change:10.4f}{below:7.3f}{gap:7.3f}{check:3d}   EMIN, NE, ESEPERMIN, ESEPER0, iqtlsave"
        in2[2] = f"{method:5s}{value:10.5f}      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)"
        ds.put(d, "a.in2", "\n".join(in2) + "\n")
        for f in ("weight", "scf2"):
            if os.path.exists(f"{d}/a.{f}"): os.remove(f"{d}/a.{f}")
        r1 = subprocess.run([f"{ap.ref}/SRC_lapw2/lapw2", "lapw2.def"], cwd=d, env=ds.env, capture_output=True, text=True)
        done = "weights written" in r1.stdout + r1.stderr
        theirs = {f: open(f"{d}/a.{f}").read() if os.path.exists(f"{d}/a.{f}") else "" for f in ("weight", "scf2")}
        for f in ("weight", "scf2"):
            if os.path.exists(f"{d}/a.{f}"): os.remove(f"{d}/a.{f}")
        r2 = subprocess.run([new, "lapw2", "a", "-fermi"], cwd=d, env=ds.env, capture_output=True, text=True)
        if not done and r2.returncode:
            refused.append(f"variant {v}: " + r2.stderr.strip()[-90:]); continue
        if not done: return job, f"variant {v}: original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
        if r2.returncode: return job, f"variant {v}: new: {r2.stderr.strip()[-250:]}"
        for f in ("weight", "scf2"):
            ours = open(f"{d}/a.{f}").read()
            if ours != theirs[f]:
                ds.put(f"{work}/{job}", f"theirs.{f}", theirs[f]); ds.put(f"{work}/{job}", f"ours.{f}", ours)
                a, b = theirs[f].splitlines(), ours.splitlines()
                first = next(((x, y) for x, y in zip(a, b) if x != y), ("", ""))
                return job, f"variant {v} ({points} k-points): case.{f} differs in {sum(x != y for x, y in zip(a, b))} of {len(a)}/{len(b)} lines, first {first}"
        states += theirs["weight"].count("\n") - 2 - points
        lines += theirs["scf2"].count("\n")
    shutil.rmtree(f"{work}/{job}")
    return job, None, (states, lines, "metal" in theirs["scf2"], refused, points)

def main():
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    crystals = list(ds.CRYSTALS)
    jobs = ["si", "gaas", *crystals, *[c + "+lo" for c in crystals[::2]], *[c + "+hdlo" for c in crystals[1::3]], *low[::3], *groups[::8]]
    jobs = [j for j in jobs if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(jobs)):
            if result[1]: failures.append(result[:2])
            elif isinstance(result[2], str): refused.append((result[0], result[2]))
            else: good.append(result)
    runs = sum(len(VARIANTS) - len(g[2][3]) for g in good)
    print(f"Fermi energy and weights of lapw2: {len(good)} of {len(jobs) - len(refused)} cases identical to the original "
          f"({sum(g[2][0] for g in good)} states with energy and weight, {sum(g[2][1] for g in good)} lines of case.scf2, "
          f"up to {max((g[2][4] for g in good), default=0)} k-points)")
    for job, _, (_, _, _, why, _) in good:
        for w in why: print(f"  {job}: refused by both: {w}")
    for job, why in refused: print(f"  not compared: {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:400]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
