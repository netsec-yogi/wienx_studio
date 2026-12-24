#!/usr/bin/env python3
"""Compare exchange and correlation in the atomic spheres (xcpot1 of lapw0) with the original: compare_xc.py WORKDIR [NAME-FILTER]

Cases and densities as in compare_coulomb.py, which also builds the instrumented original: at the end of
xcpot1.f it prints, with 17 digits, the potential and the energy density of every harmonic at every radial point,
the number of directions of the angular grid and the deviation of the fit at the sphere surface. The original
runs on one thread and its "omp simd" sums in xcpot1.f and srolyl.f are compiled as written (DECISIONS.md D-017).
Variants: +lda and +pbesol change the functional, +luseN the order of the angular rule, +long uses long LM lists.
Every number must be identical, signs of zeros included.
"""
import math, os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_coulomb as cc
from compare_dump import tokens

work, here, new = ds.work, ds.here, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_xc"
only = sys.argv[2] if len(sys.argv) > 2 else ""

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, [problem]
    code, out = ds.run([new, "dstart", "a"], d)
    if code: return job, ["dstart: " + out.strip()[-200:]]
    in0 = open(f"{d}/a.in0_std").read().splitlines()
    if len(in0) < 3: return job, ["in0_std has no line with the FFT mesh"]
    functional = "XC_LDA" if "lda" in options else "XC_PBESOL" if "pbesol" in options else "XC_PBE"
    in0[0] = f"TOT  {functional}"
    luse = next((o[4:] for o in options if o.startswith("luse")), None)
    in0[1] = f"NR2V IFFT {luse}" if luse else "NR2V IFFT      (R2V)"
    ds.put(d, "a.in0", "\n".join(in0) + "\n")
    ds.put(d, "a.inm", "MSR1  0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n")
    ds.put(d, "lapw0.def", "".join(f"{u:2d},'a.{e}','unknown','formatted',0\n" for u, e in cc.UNITS))
    c1, o1 = ds.run([f"{work}/dump_lapw0/SRC_lapw0/lapw0", "lapw0.def"], d)
    c2, o2 = ds.run([dump, "a"], d)
    if not os.path.exists(f"{d}/fort.778") or "LAPW0 END" not in o1:
        return job, [f"original: {o1.strip()[-150:]!r}; new returns {c2}: {o2.strip()[-150:]}"]
    if c2: return job, [f"new: {o2.strip()[-200:]}"]
    a, b = tokens(f"{d}/fort.778"), []
    for t in o2.split():
        try: b.append(float(t))
        except ValueError: b.append(t)
    if len(a) != len(b): return job, [f"dump has {len(a)} tokens, ours {len(b)}"]
    bad = sum(x != y or (isinstance(x, float) and math.copysign(1, x) != math.copysign(1, y)) for x, y in zip(a, b))
    if bad:
        open(f"{work}/{job}/ours.dump", "w").write(o2)
        worst = max((abs(x - y) / max(abs(x), 1e-300) for x, y in zip(a, b) if isinstance(x, float) and isinstance(y, float)), default=0)
        return job, [f"{bad} of {len(a)} numbers differ"], worst
    shutil.rmtree(f"{work}/{job}")
    return job, (len(a), [])

def main():
    cc.build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    families = {}
    for s in low: families.setdefault(s.split("_")[0], []).append(s)
    jobs = ["si", "gaas", *ds.CRYSTALS, "nacl+long", "cscl+long", "fe_bcc+long", "si+lda", "gaas+lda", "rutile+lda", "tric+lda", "nacl+lda+long",
            "si+pbesol", "mg_hcp+pbesol", "bi_a7+pbesol", "si+luse7", "rutile+luse16", "zno_wz+luse20", "nacl+luse30", "tric+luse9+lda"]
    jobs += [s for members in families.values() for s in members[:2]] + groups[::12]
    jobs = [j for j in jobs if only in j]
    good = 0; numbers = 0; failures = {}
    with ThreadPoolExecutor(6) as pool:
        for job, *result in pool.map(case, enumerate(jobs)):
            if isinstance(result[0], tuple): good += 1; numbers += result[0][0]
            else: failures.setdefault("; ".join(result[0]) + (f" (largest relative difference {result[1]:.1e})" if len(result) > 1 else ""), []).append(job)
    print(f"xc in spheres: {good} of {len(jobs)} cases identical ({numbers} numbers and labels compared)")
    for what, who in failures.items(): print(f"  {len(who):4d}  {what[:400]}\n        {' '.join(who)[:600]}")
    sys.exit(good != len(jobs))

if __name__ == "__main__": main()
