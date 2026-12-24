#!/usr/bin/env python3
"""Compare exchange and correlation between the spheres (xcpot3 of lapw0) with the original: compare_mesh.py WORKDIR [NAME-FILTER]

Cases and densities as in compare_coulomb.py, which also builds the instrumented original: after xcpot3 it
prints the star coefficients of the potential and of the energy density (VKVXC, VKEXC) with 17 digits.

This part cannot be identical bit for bit: the original transforms with FFTW and inverts the matrix of its
gradient fit with LAPACK, WienX uses its own transforms and a Cholesky inverse. For every case the script reports
the largest difference of a coefficient relative to the largest coefficient, and fails above TOLERANCE.
Variants: +lda and +pbesol change the functional, +auto lets lapw0 choose the mesh, +fac1 and +fac3 change
the enhancement factor of the mesh. Two cases with vacuum (an atom in a box, a layer) exercise the rules for
very low densities; there the plane-wave density is itself only noise around zero and differences are larger.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_coulomb as cc

work, here, new = ds.work, ds.here, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_mesh"
only = sys.argv[2] if len(sys.argv) > 2 else ""
TOLERANCE = 1e-11
ds.CRYSTALS["box_ne"] = ("P", (22.0, 22.0, 22.0, 90, 90, 90), [("Ne", 10, 1.8, 1e-4, [(0, 0, 0)])])
ds.CRYSTALS["layer_al"] = ("P", (5.4, 5.4, 36.0, 90, 90, 90), [("Al", 13, 2.3, 1e-4, [(0, 0, 0)])])
VACUUM = ("box_ne", "layer_al")

def numbers(text):
    t = text.split()
    return t[:5], [float(x) for x in t[5:]]

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem, None
    code, out = ds.run([new, "dstart", "a"], d)
    if code: return job, "dstart: " + out.strip()[-200:], None
    in0 = open(f"{d}/a.in0_std").read().splitlines()
    if len(in0) < 3: return job, "in0_std has no line with the FFT mesh", None
    functional = "XC_LDA" if "lda" in options else "XC_PBESOL" if "pbesol" in options else "XC_PBE"
    in0[0] = f"TOT  {functional}"
    in0[1] = "NR2V IFFT      (R2V)"
    mesh = in0[2].split()
    if "auto" in options: mesh[:3] = ["-1", "-1", "-1"]
    for o in options:
        if o.startswith("fac"): mesh[3] = f"{float(o[3:]):.2f}"
    in0[2] = " " + " ".join(mesh)
    ds.put(d, "a.in0", "\n".join(in0) + "\n")
    ds.put(d, "a.inm", "MSR1  0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n")
    ds.put(d, "lapw0.def", "".join(f"{u:2d},'a.{e}','unknown','formatted',0\n" for u, e in cc.UNITS))
    c1, o1 = ds.run([f"{work}/dump_lapw0/SRC_lapw0/lapw0", "lapw0.def"], d)
    r = subprocess.run([dump, "a"], cwd=d, capture_output=True, text=True, env=ds.env)
    if not os.path.exists(f"{d}/fort.779") or "LAPW0 END" not in o1:
        return job, f"original: {o1.strip()[-150:]!r}; new returns {r.returncode}: {r.stderr.strip()[-150:]}", None
    if r.returncode: return job, f"new: {r.stderr.strip()[-200:]}", None
    (ha, a), (hb, b) = numbers(open(f"{d}/fort.779").read()), numbers(r.stdout)
    if ha != hb or len(a) != len(b): return job, f"heads differ: {ha} and {hb}", None
    worst = 0.0
    for col in (0, 2):
        size = max(abs(complex(a[i], a[i + 1])) for i in range(col, len(a), 4))
        diff = max(abs(complex(a[i] - b[i], a[i + 1] - b[i + 1])) for i in range(col, len(a), 4))
        worst = max(worst, diff / size)
    low = r.stderr.split("points,")[-1].split()[0] if "points," in r.stderr else "?"
    note = f"mesh {'x'.join(ha[2:])}, {r.stderr.split()[2]} points in the fit, {low} low-density points"
    if worst > TOLERANCE and job.split("+")[0] not in VACUUM: return job, f"largest relative difference {worst:.1e} ({note})", worst
    shutil.rmtree(f"{work}/{job}")
    return job, None, (worst, note)

def main():
    cc.build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    families = {}
    for s in low: families.setdefault(s.split("_")[0], []).append(s)
    jobs = ["si", "gaas", *[c for c in ds.CRYSTALS if c not in VACUUM], "si+lda", "gaas+lda", "rutile+lda", "tric+lda", "mg_hcp+lda", "si+pbesol",
            "mg_hcp+pbesol", "bi_a7+pbesol", "si+auto", "zno_wz+auto", "u_alpha+auto", "nacl+fac1", "cscl+fac3", "tric+fac1", "bi_a7+fac1+lda",
            *VACUUM, "box_ne+lda", "layer_al+lda"]
    jobs += [s for members in families.values() for s in members[:1]] + groups[::20]
    jobs = [j for j in jobs if only in j]
    failures = []; good = []; vacuum = []
    with ThreadPoolExecutor(5) as pool:
        for job, problem, result in pool.map(case, enumerate(jobs)):
            if problem: failures.append((job, problem))
            elif job.split("+")[0] in VACUUM: vacuum.append((job, *result))
            else: good.append((job, *result))
    print(f"xc on the mesh: {len(good)} of {len(jobs) - len(vacuum)} dense cases within {TOLERANCE:.0e} of the original" +
          (f"; largest relative difference {max(g[1] for g in good):.1e} ({max(good, key=lambda g: g[1])[0]})" if good else ""))
    for job, worst, note in vacuum: print(f"  vacuum case {job}: largest relative difference {worst:.1e} ({note})")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
