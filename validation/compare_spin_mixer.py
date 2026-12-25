#!/usr/bin/env python3
"""Compare `wienx mixer` with mixer of WIEN2k 24.1 in spin-polarized calculations.

usage: compare_spin_mixer.py WORKDIR [FILTER]

Cases as in compare_spin.py. One iteration is prepared with the commands of WienX (dstart of both spins, lapw0,
kgen, lapw1, lapw2 and lcore with -up and -dn); case.scf is put together as runsp_lapw does. Then both programs
run on the same files (case.clmvalup/dn, case.clmcorup/dn, case.clmup_old, case.clmdn_old):

  1  densities of dstart as the old ones, mode PRATT with factor 0.2, 0.05, 0.5 or 1
  2  no old densities
  3  the result of the first run as old densities, the density is not renormalized (NO in case.inm)
  4  the first step of the multisecant scheme MSR1, with its state files
  5  the core densities superposed (file .lcore): `wienx dstart -lcore -up/-dn` writes case.clmscup/dn,
     case.clmcorup/dn are removed; PRATT and the first step of MSR1
  6  both spins with the files of spin up (a calculation that is spin-polarized in name only, which the original
     prints differently): PRATT and the first step of MSR1

case.scfm, case.clmsum, case.clmup, case.clmdn and case.struct must be identical byte for byte, in run 4 and in the
MSR1 steps of 5 and 6 also case.broyd1, case.broyd2 and case.broyd2001.

One kind of line of the original's case.scfm is left out: the list "PW CHANGE" runs over the first 120 plane
waves whether or not the density has that many. With fewer, the original reads past the end of its arrays and
lists, for spin up, coefficients of spin down under indices that are not plane waves (defect D-29). Lines of that
list with a number above the number of plane waves are removed before the comparison.

The original is the copy of compare_mixer.py (BLAS of WIEN2k, charge.f without OpenMP, one thread; DECISIONS D-025).
"""
import os, re, shutil, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_spin as sp
import compare_mixer as mx

work, new = ds.work, ds.new
only = sys.argv[2] if len(sys.argv) > 2 else ""
DEF = """ 5,'a.inm',      'old',    'formatted',-1
 6,'a.outputm',  'unknown','formatted',0
 7,'a.inc',       'old',    'formatted',-1
10,'a.clmup_old','unknown','formatted',0
60,'a.clmdn_old','unknown','formatted',0
17,'a.clmvalup', 'unknown','formatted',-1
18,'a.clmscup',  'unknown','formatted',0
19,'a.clmcorup', 'unknown','formatted',0
20,'a.struct',   'old',    'formatted',0
21,'a.scfm',     'unknown','formatted',0
22,'a.scf',      'unknown','formatted',0
31,'a.broyd1',   'unknown','unformatted',164896
32,'a.broyd2',   'unknown','unformatted',164896
47,'a.clmvaldn', 'unknown','formatted',-1
48,'a.clmscdn',  'unknown','formatted',0
49,'a.clmcordn', 'unknown','formatted',0
51,'a.clmup',    'unknown','formatted',0
52,'a.clmdn',    'unknown','formatted',0
11,'a.clmsum',   'unknown','formatted',0
"""
OUT = ("scfm", "clmsum", "clmup", "clmdn", "struct")

def pratt(k, norm="YES"):
    return f"PRATT   0.0   {norm:3s}  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n{mx.FACTORS[k % 4]}            mixing FACTOR\n"

def lines(d):
    return sum(open(f"{d}/a.{e}").read().count("\n") for e in OUT[:4])

def case(arg):
    """Returns (job, failure, refusal, numbers)."""
    n, job = arg
    failure, refusal, complex_ = sp.prepare(job, n)
    if failure or refusal: return job, failure, refusal, None
    d = f"{work}/{job}/in"
    c = ["-c"] * complex_
    if not os.path.exists(f"{d}/a.inc"): shutil.copy(f"{d}/a.inc_st", f"{d}/a.inc")
    for spin in ("up", "dn"):
        code, out = ds.run([new, "lapw2", "a", f"-{spin}", *c], d)
        if code: return job, None, f"lapw2 -{spin} refuses: " + out.strip()[-120:], None
        code, out = ds.run([new, "lcore", "a", f"-{spin}"], d)
        if code or not os.path.exists(f"{d}/a.clmcor{spin}"): return job, None, f"lcore -{spin} refuses: " + out.strip()[-120:], None
    ds.put(d, "a.scf", "".join(open(f"{d}/a.scf{e}").read() for e in ("0", "1up", "1dn", "2up", "2dn", "cup", "cdn")))
    ds.put(d, "mixer.def", DEF)
    start = {s: open(f"{d}/a.clm{s}").read() for s in ("up", "dn")}
    def old(texts):
        for s in ("up", "dn"): ds.put(d, f"a.clm{s}_old", texts[s])
    waves = int(next(l for l in open(f"{d}/a.clmvalup") if "NUMBER OF PW" in l).split()[0])
    def fix(scfm):
        return "".join(l for l in scfm.splitlines(True) if not (re.match(r":P(UP|DN|TO)\d{3}:", l) and int(l[4:7]) > waves))
    def run(tag, state=False):
        problem, refusal = mx.both(d, tag, state=state, OUT=OUT, fix=fix)
        return problem, refusal, 0 if problem or refusal else lines(d)
    counts = {"complex": complex_, "notes": []}
    # 1: with the densities of dstart as the old ones
    old(start); ds.put(d, "a.inm", pratt(n))
    problem, refusal, counts["pratt"] = run("old densities")
    if problem: return job, problem, None, None
    if refusal: return job, None, refusal, None
    scfm = open(f"{d}/a.scfm").read()
    counts["moment"] = float(next(l for l in scfm.splitlines() if l.startswith(":MMTOT:")).split("=")[1]) if ":MMTOT:" in scfm else None
    counts["forces"] = scfm.count(":FGL")
    mixed = {s: open(f"{d}/a.clm{s}").read() for s in ("up", "dn")}
    # 2: without old densities
    for s in ("up", "dn"): os.remove(f"{d}/a.clm{s}_old")
    problem, refusal, k = run("no old densities")
    if problem or refusal: return job, problem or refusal, None, None
    counts["pratt"] += k
    # 3: without renormalization
    old(mixed); ds.put(d, "a.inm", pratt(n + 1, "NO"))
    problem, refusal, k = run("no renormalization")
    if problem or refusal: return job, problem or refusal, None, None
    counts["pratt"] += k
    # 4: the first step of the multisecant mixer
    old(start); ds.put(d, "a.inm", mx.MSR1)
    problem, refusal, counts["msr1"] = run("first MSR1 step", state=True)
    if problem: return job, problem, None, None
    counts["compensated"] = bool(counts["msr1"]) and ":INFO: Pseudo Compensation" in open(f"{d}/a.scfm").read()
    # 5: the core densities superposed
    counts["superposed"] = 0
    kept = {s: open(f"{d}/a.clmcor{s}").read() for s in ("up", "dn")}
    for s in ("up", "dn"):
        code, out = ds.run([new, "dstart", "a", "-lcore", f"-{s}"], d)
        if code or not os.path.exists(f"{d}/a.clmsc{s}"): return job, f"dstart -lcore -{s}: {out.strip()[-200:]}", None, None
        os.remove(f"{d}/a.clmcor{s}")
    ds.put(d, ".lcore", ""); old(start); ds.put(d, "a.inm", pratt(n + 2))
    problem, refusal, k = run("superposed core densities")
    if problem: return job, problem, None, None
    if refusal: counts["notes"].append(refusal)
    if not refusal:
        if ":CINT001" not in open(f"{d}/a.scfm").read(): return job, "superposed core densities: no :CINT line", None, None
        ds.put(d, "a.inm", mx.MSR1)
        problem, refusal, k2 = run("superposed core densities, first MSR1 step", state=True)
        if problem: return job, problem, None, None
        counts["superposed"] = k + k2
    for s in ("up", "dn"):
        os.remove(f"{d}/a.clmsc{s}"); ds.put(d, f"a.clmcor{s}", kept[s])
    os.remove(f"{d}/.lcore")
    # 6: both spins the same
    shutil.copy(f"{d}/a.clmvalup", f"{d}/a.clmvaldn"); shutil.copy(f"{d}/a.clmcorup", f"{d}/a.clmcordn")
    old({"up": start["up"], "dn": start["up"]}); ds.put(d, "a.inm", pratt(n + 3))
    problem, refusal, k = run("both spins the same")
    if problem: return job, problem, None, None
    counts["same"] = 0
    if refusal: counts["notes"].append(refusal)
    if not refusal:
        if ":MMTOT:" in open(f"{d}/a.scfm").read(): return job, "both spins the same: moments are printed", None, None
        ds.put(d, "a.inm", mx.MSR1)
        problem, refusal, k2 = run("both spins the same, first MSR1 step", state=True)
        if problem: return job, problem, None, None
        counts["same"] = k + k2
    shutil.rmtree(f"{work}/{job}")
    return job, None, None, counts

def main():
    mx.build()
    jobs = [j for j in ds.CRYSTALS if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(6) as pool:
        for job, failure, refusal, counts in pool.map(case, enumerate(jobs)):
            if failure: failures.append((job, failure))
            elif refusal: refused.append((job, refusal))
            else: good.append((job, counts))
    g = [c for _, c in good]
    moments = [abs(c["moment"]) for c in g if c["moment"] is not None]
    print(f"mixer, spin-polarized (PRATT): {len(good)} of {len(good) + len(failures)} cases identical to the original in three runs each "
          f"({sum(c['pratt'] for c in g)} lines of case.scfm, clmsum, clmup, clmdn; {sum(c['complex'] for c in g)} cases complex, "
          f"{sum(1 for c in g if c['forces'])} with force lines; spin moments up to {max(moments, default=0):.3f}, "
          f"{sum(m > 0.01 for m in moments)} above 0.01)")
    print(f"first step of MSR1: {sum(1 for c in g if c['msr1'])} of these identical, with case.broyd1, broyd2, broyd2001 byte for byte "
          f"({sum(c['compensated'] for c in g)} with pseudo-charge compensation)")
    print(f"superposed core densities (.lcore): {sum(1 for c in g if c['superposed'])} identical with PRATT and in the first step of MSR1")
    print(f"both spins the same density: {sum(1 for c in g if c['same'])} identical with PRATT and in the first step of MSR1")
    for job, c in good:
        for note in c["notes"]: print(f"  {job}: {note[:200]}")
    for job, reason in refused: print(f"  not compared, {job}: {reason[:200]}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:400]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
