#!/usr/bin/env python3
"""Compare `wienx mixer` with mixer of WIEN2k 24.1 in its mode PRATT.

usage: compare_mixer.py WORKDIR [FILTER]

Cases as in compare_alm.py. One iteration is prepared with the commands of WienX (dstart, lapw0, kgen, lapw1,
lapw2, lcore); case.scf is put together as run_lapw does. Then both programs run on the same files, three times:

  1  density of dstart as the old density, mixing factor 0.2, 0.05, 0.5 or 1; case.struct as symmetry wrote it,
     so that the block of precise positions is written
  2  no old density; case.struct as the first run left it
  3  the result of the first run as old density, the density is not renormalized (NO in case.inm)

case.scfm, case.clmsum and case.struct must be identical byte for byte.

The original runs on one thread, in a copy that is linked with the BLAS routines that come with WIEN2k
(SRC_lib/blas_lapw) and whose charge.f is compiled without OpenMP: the kernels of OpenBLAS for DAXPY and ZAXPY
use fused multiply-add, which changes the last digit of some mixed numbers (DECISIONS D-025).
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_alm as alm

work, here, ref, new = ds.work, ds.here, ds.ref, ds.new
original = f"{work}/dump_mixer/SRC_mixer/mixer"
MARK = "# wienx mixer 1"

def build():
    """A copy of the original mixer that is linked with the BLAS routines that come with WIEN2k (SRC_lib/blas_lapw)
    in place of those of OpenBLAS, and whose charge.f is compiled without OpenMP (DECISIONS D-017, D-025)."""
    top = f"{work}/dump_mixer"; d = f"{top}/SRC_mixer"
    if os.path.exists(f"{d}/Makefile") and MARK in open(f"{d}/Makefile").read() and os.path.exists(original): return
    shutil.rmtree(top, ignore_errors=True); os.makedirs(top)
    shutil.copytree(f"{ref}/SRC_mixer", d, symlinks=True)
    for lib in ("SRC_lib", "SRC_Globals"):
        if os.path.exists(f"{ref}/{lib}"): os.symlink(f"{ref}/{lib}", f"{top}/{lib}")
    plain = "-ffree-form -O2 -fno-tree-vectorize -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch -I/usr/include"
    blas = os.path.realpath(f"{here}/../../wien2k-src/SRC_lib/blas_lapw/blas_lapw1.f")
    subprocess.run(["gfortran", "-ffree-form", "-ffree-line-length-none", "-O2", "-fno-tree-vectorize", "-std=legacy", "-w", "-c", blas, "-o", f"{d}/blas_wien.o"], check=True, capture_output=True)
    m = open(f"{d}/Makefile").read()
    m += f"\n{MARK}\ncharge.o: charge.f\n\tgfortran {plain} -c charge.f\n"
    open(f"{d}/Makefile", "w").write(m)
    for f in ("charge.o", "mixer"):
        if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
    r = subprocess.run(["make", "-C", d, "FC=gfortran", "CC=gcc", "FGEN=", "OMP_SWITCH=-fopenmp", f"FOPT={plain} -fopenmp",
                        "LDFLAGS=-fopenmp", "LIBS=blas_wien.o -lopenblas", "R_LIBS=blas_wien.o -lopenblas"], capture_output=True, text=True)
    if not os.path.exists(original): sys.exit("cannot build the original mixer:\n" + (r.stdout + r.stderr)[-1500:])
    symbols = subprocess.run(["nm", original], capture_output=True, text=True).stdout
    if " T daxpy_" not in symbols or " T zaxpy_" not in symbols: sys.exit("the copy of mixer does not hold the BLAS of WIEN2k")
FACTORS = ["0.20", "0.05", "0.50", "1.00"]
DEF = """ 5,'a.inm',       'old',    'formatted',-1
 6,'a.outputm',   'unknown','formatted',0
 7,'a.inc',       'old',    'formatted',-1
10,'a.clmsum_old','unknown','formatted',0
17,'a.clmval',    'unknown','formatted',-1
18,'a.clmsc',     'unknown','formatted',0
19,'a.clmcor',    'unknown','formatted',0
20,'a.struct',    'old',    'formatted',0
21,'a.scfm',      'unknown','formatted',0
22,'a.scf',       'unknown','formatted',0
31,'a.broyd1',    'unknown','unformatted',164896
32,'a.broyd2',    'unknown','unformatted',164896
51,'a.clmsum',    'unknown','formatted',0
"""
OUT = ("scfm", "clmsum", "struct")

def both(d, tag):
    """Runs the original and the new command on the files in d. Returns a message if their files differ."""
    keep = {e: open(f"{d}/a.{e}").read() for e in ("struct",)}
    for e in ("scfm", "clmsum", "broyd1", "broyd2"):
        if os.path.exists(f"{d}/a.{e}"): os.remove(f"{d}/a.{e}")
    r = subprocess.run([original, "mixer.def"], cwd=d, env=ds.env, capture_output=True, text=True)
    theirs = {e: open(f"{d}/a.{e}").read() if os.path.exists(f"{d}/a.{e}") else None for e in OUT}
    for e in ("scfm", "clmsum"):
        if os.path.exists(f"{d}/a.{e}"): os.remove(f"{d}/a.{e}")
    ds.put(d, "a.struct", keep["struct"])
    code, out = ds.run([new, "mixer", "a"], d)
    stopped = "MIXER END" not in r.stdout + r.stderr
    if stopped and code: return None, f"{tag}: refused by both: {out.strip()[-100:]}"
    if stopped: return f"{tag}: original: {(r.stdout + r.stderr).strip()[-200:]!r}", None
    if code: return f"{tag}: new: {out.strip()[-250:]}", None
    for e in OUT:
        ours = open(f"{d}/a.{e}").read()
        if ours != theirs[e]:
            for f, text in (("ours", ours), ("theirs", theirs[e])): open(f"{d}/{f}.{e}", "w").write(text)
            u, v = theirs[e].splitlines(), ours.splitlines()
            first = next(((n + 1, p, q) for n, (p, q) in enumerate(zip(u, v)) if p != q), (min(len(u), len(v)) + 1, "", ""))
            return f"{tag}: case.{e} differs in {sum(p != q for p, q in zip(u, v))} of {len(u)}/{len(v)} lines, first {first}", None
    return None, None

def case(arg):
    n, job = arg
    problem, refusal, complex_ = alm.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem
    if refusal: return job, None, refusal
    code, out = ds.run([new, "lapw2", "a"] + ["-c"] * complex_, d)
    if code: return job, None, "lapw2 refuses: " + out.strip()[-120:]
    base = job.split("+")[0]
    if base in ("si", "gaas"): shutil.copy(f"{here}/reference/{base}/{base}.inc", f"{d}/a.inc")
    elif not os.path.exists(f"{d}/a.inc"): shutil.copy(f"{d}/a.inc_st", f"{d}/a.inc")
    code, out = ds.run([new, "lcore", "a"], d)
    if code or not os.path.exists(f"{d}/a.clmcor"): return job, None, "lcore refuses: " + out.strip()[-120:]
    ds.put(d, "a.scf", "".join(open(f"{d}/a.scf{e}").read() for e in "012c"))
    ds.put(d, "mixer.def", DEF)
    start = open(f"{d}/a.clmsum").read()
    counts = [0, 0, 0]
    # 1: with the density of dstart as the old one
    ds.put(d, "a.clmsum_old", start)
    ds.put(d, "a.inm", f"PRATT   0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n{FACTORS[n % 4]}            mixing FACTOR\n")
    problem, refusal = both(d, "old density")
    if problem: return job, problem
    if refusal: return job, None, refusal
    mixed = open(f"{d}/a.clmsum").read()
    counts[0] = mixed.count("\n") + open(f"{d}/a.scfm").read().count("\n")
    # 2: without an old density
    os.remove(f"{d}/a.clmsum_old")
    problem, refusal = both(d, "no old density")
    if problem: return job, problem
    counts[1] = open(f"{d}/a.clmsum").read().count("\n") + open(f"{d}/a.scfm").read().count("\n")
    # 3: without renormalization
    ds.put(d, "a.clmsum_old", mixed)
    ds.put(d, "a.inm", f"PRATT   0.0   NO   (BROYD/PRATT, BG charge (-1 for core hole), norm)\n{FACTORS[(n + 1) % 4]}            mixing FACTOR\n")
    problem, refusal = both(d, "no renormalization")
    if problem: return job, problem
    counts[2] = open(f"{d}/a.clmsum").read().count("\n") + open(f"{d}/a.scfm").read().count("\n")
    forces = open(f"{d}/a.scfm").read().count(":FGL")
    shutil.rmtree(f"{work}/{job}")
    return job, None, (sum(counts), forces, complex_)

def main():
    alm.only = sys.argv[2] if len(sys.argv) > 2 else ""
    build()
    todo = alm.jobs()
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(todo)):
            if result[1]: failures.append(result)
            elif isinstance(result[2], str): refused.append(result)
            else: good.append(result)
    print(f"mixer (PRATT): {len(good)} of {len(good) + len(failures)} cases identical to the original in three runs each "
          f"({sum(g[2][0] for g in good)} lines of case.scfm and case.clmsum, {sum(g[2][2] for g in good)} cases complex, "
          f"{sum(1 for g in good if g[2][1])} with force lines)")
    for job, _, why in refused: print(f"  not compared: {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem}")
    sys.exit(1 if failures else 0)

if __name__ == "__main__":
    main()
