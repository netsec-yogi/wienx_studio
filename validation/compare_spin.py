#!/usr/bin/env python3
"""Compare `wienx lapw2 -up` and `-dn` with the original lapw2: compare_spin.py WORKDIR [NAME-FILTER]

Spin-polarized calculations on the crystals of compare_dstart.py. Inputs of both programs: the spin densities of
`wienx dstart` (-up, -dn) for the atoms as lstart polarizes them, the potentials of `wienx lapw0` (compared with
the original's by compare_potential.py, variants +sp), k-points of `wienx kgen`, eigenvalues and eigenvectors of
`wienx lapw1 -up` and `-dn`.

The original is the build of compare_alm.py (no vectorization, charge.f without OpenMP, one thread; its additional
write statements do not change its files), called with the files `x lapw2 -up` and `x lapw2 -dn` name: the
eigenvalues of the spin asked for on unit 30, those of the other spin on unit 29.

Required for each spin:
  case.scf2up/dn      byte for byte (Fermi energy from both spins, the gap of all states and of this spin, ranges and
                      occupation of the bands, charges, partial charges, sum of eigenvalues)
  case.weightup/dn    byte for byte
  case.clmvalup/dn    as compare_alm.py requires case.clmval: sphere part the same text with numbers within 1e-11 of
                      the largest value of their function, the same stars with coefficients within 1e-11 of the
                      largest one
Variants: +temp and +temps replace the tetrahedron method by the Fermi function (0.004 Ry), +lda the functional.
Cases that both programs refuse are listed with the reason.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_hs as hs
import compare_fermi as fm
import compare_alm as am

work, here, new = ds.work, ds.here, ds.new
ds.env["OMP_NUM_THREADS"] = "1"
only = sys.argv[2] if len(sys.argv) > 2 else ""
SPINS = (("up", "dn"), ("dn", "up"))

def units(spin, other):
    names = {"nsh": "nsh" + spin, "clmval": "clmval" + spin, "vector": "vector" + spin, "vsp": "vsp" + spin, "vns": "vns" + spin,
             "scf2": "scf2" + spin, "weight": "weight" + spin, "weightdn": "weight" + other, "energydum": "energy" + other,
             "energy": "energy" + spin, "output2": "output2" + spin, "qtl": "qtl" + spin, "vorb": "vorb" + spin}
    return "".join(f"{u:2d},'a.{names.get(e, e)}','{s}','{f}',{r}\n" for u, e, s, f, r in fm.UNITS)

def prepare(job, n):
    """One spin-polarized iteration up to lapw1 of both spins and the input of lapw2, with the commands of WienX.
    Returns (failure, refusal, complex)."""
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return problem, None, None
    if not os.path.exists(f"{d}/a.rspup"): return "lstart wrote no spin densities", None, None
    for spin in ([], ["-up"], ["-dn"]):
        code, out = ds.run([new, "dstart", "a", *spin], d)
        if code: return f"dstart {spin}: " + out.strip()[-200:], None, None
    in0 = open(f"{d}/a.in0_std").read().splitlines()
    in0[0] = "TOT  XC_LDA" if "lda" in options else "TOT  XC_PBE"
    ds.put(d, "a.in0", "\n".join(in0) + "\n")
    ds.put(d, "a.inm", "MSR1  0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n")
    code, out = ds.run([new, "lapw0", "a"], d)
    if code: return "lapw0: " + out.strip()[-200:], None, None
    complex_ = not hs.inversion(f"{d}/a.struct")
    c = ["-c"] * complex_
    code, out = ds.run([new, "kgen", "a", *fm.MESHES[n % len(fm.MESHES)]], d)
    if code: return "kgen: " + out.strip()[-200:], None, None
    in1 = open(f"{d}/a.in1").read().splitlines()
    in1[1] = f"{min(float(in1[1][:6]), 5.5):6.2f}" + in1[1][6:]
    ds.put(d, "a.in1", "\n".join(in1) + "\n"); shutil.copy(f"{d}/a.in1", f"{d}/a.in1c")
    for spin, _ in SPINS:
        code, out = ds.run([new, "lapw1", "a", f"-{spin}", *c], d)
        if code: return None, f"lapw1 -{spin} refuses: " + out.strip()[-120:], None
    if not os.path.exists(f"{d}/a.in2"): shutil.copy(f"{d}/a.in2c", f"{d}/a.in2")
    in2 = open(f"{d}/a.in2").read().splitlines()
    if "temp" in options: in2[2] = "TEMP     0.004      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)"
    if "temps" in options: in2[2] = "TEMPS    0.004      (GAUSS,ROOT,TEMP,TETRA,ALL      eval)"
    ds.put(d, "a.in2", "\n".join(in2) + "\n"); shutil.copy(f"{d}/a.in2", f"{d}/a.in2c")
    return None, None, complex_

def case(arg):
    """Returns (job, failure, refusal, numbers)."""
    n, job = arg
    failure, refusal, complex_ = prepare(job, n)
    if failure or refusal: return job, failure, refusal, None
    d = f"{work}/{job}/in"
    c = ["-c"] * complex_
    exe = am.original(complex_)
    worst, moment = 0.0, []
    for spin, other in SPINS:
        ds.put(d, "lapw2.def", units(spin, other))
        r1 = subprocess.run([exe, "lapw2.def"], cwd=d, env=ds.env, capture_output=True, text=True)
        files = [f"scf2{spin}", f"weight{spin}", f"clmval{spin}"]
        done = "LAPW2 END" in r1.stdout + r1.stderr
        if done:
            for f in files: os.rename(f"{d}/a.{f}", f"{d}/ref.{f}")
        code, out = ds.run([new, "lapw2", "a", f"-{spin}", *c], d)
        if not done:
            if code: return job, None, f"lapw2 -{spin} refused by both: " + out.strip()[-120:], None
            return job, f"original -{spin}: {(r1.stdout + r1.stderr).strip()[-200:]!r}", None, None
        if code and "QTL-B" not in out: return job, f"wienx lapw2 -{spin}: " + out.strip()[-250:], None, None
        for f in files[:2]:
            if open(f"{d}/a.{f}").read() != open(f"{d}/ref.{f}").read(): return job, f"case.{f} is not the file of the original", None, None
        theirs, ours = open(f"{d}/ref.clmval{spin}").read(), open(f"{d}/a.clmval{spin}").read()
        mark = "    VALENCE CHARGE DENSITY IN INTERSTITIAL"
        problem = am.clm_text(theirs[:theirs.find(mark)], ours[:ours.find(mark)])
        if problem: return job, f"case.clmval{spin}: " + problem, None, None
        problem, stars, w = am.plane_waves(theirs[theirs.find(mark):], ours[ours.find(mark):])
        if problem: return job, f"case.clmval{spin}, interstitial: " + problem, None, None
        worst = max(worst, w)
        scf = open(f"{d}/ref.scf2{spin}").read()
        moment.append(float(next(l for l in scf.splitlines() if l.startswith(":CHA  :")).split("=")[1]))
    insulating = ":GAP (this spin):    0.0" not in scf
    shutil.rmtree(f"{work}/{job}")
    return job, None, None, (worst, moment[0] - moment[1], insulating, complex_)

def main():
    am.build()
    crystals = list(ds.CRYSTALS)
    jobs = crystals + [f"{c}+temp" for c in crystals[::2]] + [f"{c}+temps" for c in crystals[1::3]] + [f"{c}+lda" for c in crystals[2::4]]
    jobs = [j for j in jobs if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(6) as pool:
        for job, failure, refusal, numbers in pool.map(case, enumerate(jobs)):
            if failure: failures.append((job, failure))
            elif refusal: refused.append((job, refusal))
            else: good.append((job, numbers))
    print(f"lapw2 -up/-dn: {len(good)} of {len(jobs) - len(refused)} cases agree: scf2 and weight of both spins byte for byte, clmval within tolerance "
          f"(plane waves at most {max((g[1][0] for g in good), default=0):.1e} of the largest)")
    print(f"  {sum(g[1][3] for g in good)} complex; spin moments of the cell from {min((g[1][1] for g in good), default=0):.3f} to "
          f"{max((g[1][1] for g in good), default=0):.3f}, {sum(abs(g[1][1]) > 0.01 for g in good)} cases with a moment above 0.01; "
          f"{sum(g[1][2] for g in good)} with a gap in the spin compared last")
    for job, reason in refused: print(f"  not compared, {job}: {reason[:200]}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
