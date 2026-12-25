#!/usr/bin/env python3
"""Compare the files of `wienx lapw0` with those the original lapw0 writes: compare_potential.py WORKDIR [NAME-FILTER]

Cases, densities and variants as in compare_mesh.py. The original runs with the option R2V and writes case.vcoul,
case.r2v, case.vtotal, case.vsp, case.vns and case.scf0; `wienx lapw0` writes the same six files. Required:
case.vcoul and case.vsp identical byte for byte; case.scf0 identical except that numbers printed from plane-wave
sums (:DEN, :INTRV, :EXC, :EBG, :VZERO and the like) may differ by one unit of their last digit, and the mean
potential of low-density points, printed with 17 digits, by 1e-9 of its value; in case.r2v, case.vtotal and case.vns everything up to the plane-wave list (the potentials in the spheres as printed,
with 13 digits) identical, the plane-wave coefficients within TOLERANCE of the largest one (they pass through a
Fourier transform, see compare_mesh.py). Cases with vacuum are reported separately.
With +sp the calculation is spin-polarized: the spin densities come from `dstart -up` and `dstart -dn`, and both
programs write case.vspup, case.vspdn, case.vnsup, case.vnsdn, case.r2v, case.r2vdn, case.vtotal and case.vtotaldn,
which are compared like their counterparts.
Further variants here: +kxc asks for the energy components, +bg charges the cell with 0.3 electrons, +scf takes
the self-consistent density of the reference SCF run (silicon, GaAs) instead of the superposition of atoms.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_coulomb as cc

work, here, new = ds.work, ds.here, ds.new
only = sys.argv[2] if len(sys.argv) > 2 else ""
TOLERANCE = 1e-11
ds.CRYSTALS["box_ne"] = ("P", (22.0, 22.0, 22.0, 90, 90, 90), [("Ne", 10, 1.8, 1e-4, [(0, 0, 0)])])
ds.CRYSTALS["layer_al"] = ("P", (5.4, 5.4, 36.0, 90, 90, 90), [("Al", 13, 2.3, 1e-4, [(0, 0, 0)])])
FILES = ("vcoul", "r2v", "vtotal", "vsp", "vns", "scf0")
# Lines of case.scf0 whose numbers come from plane-wave coefficients: there the last printed digit may differ by one.
# further files the original opens when it runs spin-polarized
SPIN_UNITS = [(92, "vtaudn"), (93, "clmcorup"), (94, "clmcordn"), (95, "taucorup"), (96, "taucordn")]
SPIN_FILES = ("vcoul", "r2v", "r2vdn", "vtotal", "vtotaldn", "vspup", "vspdn", "vnsup", "vnsdn", "scf0")
COUNTS = {"field gradients": 0, "force lines": 0, "cases with low-density average": 0, "spin-polarized cases whose two potentials differ": 0}
ROUNDED = (":DEN", ":INTRV", ":EXC", ":EBG", ":VZER", "       ELS_POTENTIAL", " :INFO  :V_xc")
VACUUM = ("box_ne", "layer_al")

def split(text):
    """The part before the plane waves, their indices and their coefficients."""
    lines = text.splitlines()
    at = next(i for i, l in enumerate(lines) if "NUMBER OF PW" in l) + 1
    waves = [(l[:18], complex(float(l[18:37]), float(l[37:56]))) for l in lines[at:]]
    return lines[:at], [w[0] for w in waves], [w[1] for w in waves]

def scf_difference(a, b):
    """None if two scf0 files agree: identical, except a unit of the last digit of numbers on the ROUNDED lines."""
    a, b = a.splitlines(), b.splitlines()
    if len(a) != len(b): return f"{len(a)} and {len(b)} lines"
    for x, y in zip(a, b):
        if x == y: continue
        if not x.startswith(ROUNDED): return f"{x!r} and {y!r}"
        tx, ty = x.split(), y.split()
        if len(tx) != len(ty): return f"{x!r} and {y!r}"
        for u, v in zip(tx, ty):
            if u == v: continue
            try: fu, fv = float(u), float(v)
            except ValueError: return f"{x!r} and {y!r}"
            digits = len(u.split("E")[0].split(".")[1]) if "." in u else 0
            exponent = int(u.split("E")[1]) if "E" in u else 0
            # the mean potential of the low-density points is printed with 17 digits: compare it as a number
            limit = 1e-9 * abs(fu) if x.startswith(" :INFO") else 1.5 * 10.0 ** (exponent - digits)
            if abs(fu - fv) > limit: return f"{x!r} and {y!r}"
    return None

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem, None
    if "scf" in options:
        # the self-consistent density of the reference SCF run instead of the superposition of atoms
        base = job.split("+")[0]
        shutil.copy(f"{here}/reference/{base}/{base}.clmsum", f"{d}/a.clmsum")
        in0 = open(f"{here}/reference/{base}/{base}.in0").read().splitlines()
    else:
        code, out = ds.run([new, "dstart", "a"], d)
        if code: return job, "dstart: " + out.strip()[-200:], None
        if "sp" in options:
            # the spin densities of the atoms as lstart polarizes them
            if not os.path.exists(f"{d}/a.rspup"): return job, "lstart wrote no spin densities", None
            for spin in ("-up", "-dn"):
                code, out = ds.run([new, "dstart", "a", spin], d)
                if code: return job, f"dstart {spin}: " + out.strip()[-200:], None
        in0 = open(f"{d}/a.in0_std").read().splitlines()
    if len(in0) < 3: return job, "in0_std has no line with the FFT mesh", None
    functional = "XC_LDA" if "lda" in options else "XC_PBESOL" if "pbesol" in options else "XC_PBE"
    in0[0] = f"{'KXC' if 'kxc' in options else 'TOT'}  {functional}"
    in0[1] = "R2V  IFFT      (R2V)"
    mesh = in0[2].split()
    if "auto" in options: mesh[:3] = ["-1", "-1", "-1"]
    for o in options:
        if o.startswith("fac"): mesh[3] = f"{float(o[3:]):.2f}"
    in0[2] = " " + " ".join(mesh)
    ds.put(d, "a.in0", "\n".join(in0) + "\n")
    ds.put(d, "a.inm", f"MSR1  {'0.3' if 'bg' in options else '0.0'}   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n")
    sp = "sp" in options
    names = {"vsp": "vspup", "vns": "vnsup"} if sp else {}
    files = SPIN_FILES if sp else FILES
    ds.put(d, "lapw0.def", "".join(f"{u:2d},'a.{names.get(e, e)}','unknown','formatted',0\n" for u, e in cc.UNITS + SPIN_UNITS * sp))
    c1, o1 = ds.run([f"{work}/dump_lapw0/SRC_lapw0/lapw0", "lapw0.def"], d)
    if "LAPW0 END" not in o1: return job, f"original: {o1.strip()[-150:]!r}", None
    for e in files: os.rename(f"{d}/a.{e}", f"{d}/ref.{e}")
    r = subprocess.run([new, "lapw0", "a"], cwd=d, capture_output=True, text=True, env=ds.env)
    if r.returncode: return job, f"new: {(r.stderr + r.stdout).strip()[-200:]}", None
    for e in ("vcoul", "vspup", "vspdn") if sp else ("vcoul", "vsp"):
        if open(f"{d}/a.{e}", "rb").read() != open(f"{d}/ref.{e}", "rb").read(): return job, f"{e} differs", None
    if sp:
        if "       SPINPOLARIZED" not in open(f"{d}/ref.scf0").read(): return job, "the original did not run spin-polarized", None
        COUNTS["spin-polarized cases whose two potentials differ"] += open(f"{d}/ref.vspup").read() != open(f"{d}/ref.vspdn").read()
    reference = open(f"{d}/ref.scf0").read()
    COUNTS["field gradients"] += reference.count(":EFG"); COUNTS["force lines"] += reference.count(":FHF")
    COUNTS["cases with low-density average"] += ":INFO  :V_xc-up" in reference
    difference = scf_difference(reference, open(f"{d}/a.scf0").read())
    if difference: return job, f"scf0: {difference}", None
    worst = 0.0
    for e in [e for e in files if e.startswith(("r2v", "vtotal", "vns"))]:
        (ha, ka, a), (hb, kb, b) = split(open(f"{d}/ref.{e}").read()), split(open(f"{d}/a.{e}").read())
        if ha != hb: return job, f"{e}: the part in the spheres differs", None
        if ka != kb: return job, f"{e}: the lists of plane waves differ", None
        worst = max(worst, max(abs(x - y) for x, y in zip(a, b)) / max(abs(x) for x in a))
    if worst > TOLERANCE and job.split("+")[0] not in VACUUM: return job, f"largest relative difference {worst:.1e}", worst
    shutil.rmtree(f"{work}/{job}")
    return job, None, (worst, r.stdout.splitlines()[1])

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
            "mg_hcp+pbesol", "bi_a7+pbesol", "si+scf", "gaas+scf", "si+scf+kxc", "gaas+scf+lda", "si+kxc", "tric+kxc", "rutile+kxc", "nacl+bg", "tric+bg", "zno_wz+bg", "si+auto", "zno_wz+auto", "u_alpha+auto", "nacl+fac1", "cscl+fac3", "tric+fac1", "bi_a7+fac1+lda",
            *VACUUM, "box_ne+lda", "layer_al+lda"]
    # spin-polarized: the same crystals with the spin densities of the atoms, some with other functionals and options
    jobs += [f"{c}+sp" for c in ds.CRYSTALS] + ["rutile+sp+lda", "tric+sp+lda", "mg_hcp+sp+pbesol", "bi_a7+sp+pbesol", "tric+sp+kxc", "rutile+sp+kxc",
                                               "nacl+sp+bg", "zno_wz+sp+bg", "u_alpha+sp+auto", "cscl+sp+fac3", "box_ne+sp+lda"]
    jobs += [s for members in families.values() for s in members[:1]] + groups[::20]
    jobs = [j for j in jobs if only in j]
    failures = []; good = []; vacuum = []
    with ThreadPoolExecutor(5) as pool:
        for job, problem, result in pool.map(case, enumerate(jobs)):
            if problem: failures.append((job, problem))
            elif job.split("+")[0] in VACUUM: vacuum.append((job, *result))
            else: good.append((job, *result))
    print(f"potential files: {len(good)} of {len(jobs) - len(vacuum)} dense cases agree (spheres as printed, plane waves within {TOLERANCE:.0e})" +
          (f"; largest relative difference {max(g[1] for g in good):.1e} ({max(good, key=lambda g: g[1])[0]})" if good else ""))
    print("  scf0 files of the original held " + ", ".join(f"{v} {k}" for k, v in COUNTS.items()))
    for job, worst, note in vacuum: print(f"  vacuum case {job}: largest relative difference {worst:.1e} ({note})")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
