#!/usr/bin/env python3
"""Compare dstart with the original: compare_dstart.py WORKDIR [NAME-FILTER]

Cases: the reference SCF cases, real crystals of every lattice type, and the synthetic structures of
make_structs.py (every lattice type, a sample of the point groups). Inputs come from `wienx symmetry` and
`wienx lstart`, which are validated against the original separately. Each case runs without spin and for both
spins, with varied RKMAX and GMAX; some also with -lcore, -fft, a different angular order and long LM lists.
The density files (clmsum, clmup, clmdn, clmsc) and in0_std must be byte-identical.

The original is rebuilt in WORKDIR with two changes, see docs/NUMERICAL_ALGORITHMS.md (D-17, D-18):
  * tau_mode, which it leaves undefined, is set to false in init.F;
  * -fno-tree-vectorize, because gfortran otherwise calls the vector versions of exp and sin of glibc,
    which round differently from the scalar ones.
"""
import os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here))
ref = f"{root}/wienx/.reference"; new = os.environ.get("WIENX_BIN") or f"{root}/wienx/target/release/wienx"
work = os.path.abspath(sys.argv[1]); os.makedirs(work, exist_ok=True)
only = sys.argv[2] if len(sys.argv) > 2 else ""
env = dict(os.environ, WIENROOT=f"{ref}/wienroot", PATH=f"{ref}/wienroot:" + os.environ["PATH"], SCRATCH="./", EDITOR="cat",
           OMP_NUM_THREADS="2")

def build():
    d = f"{work}/fixed_dstart"
    if not os.path.isdir(d): shutil.copytree(f"{ref}/SRC_dstart", d)
    p = f"{d}/init.F"
    if os.path.islink(p): raise SystemExit("init.F is a link")
    text = open(p).read()
    if "tau_mode=.false." not in text:
        text, n = re.subn(r"\n( *)potential=\.false\.", r"\n\1potential=.false.\n\1tau_mode=.false.", text, count=1)
        if n != 1: raise SystemExit("init.F: line to patch not found")
        os.chmod(p, 0o644); open(p, "w").write(text)
        for f in os.listdir(d):
            if f.endswith((".o", ".mod")) or f == "dstart": os.remove(f"{d}/{f}")
    flags = "-ffree-form -O2 -fno-tree-vectorize -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch -DFFTW3 -I/usr/include"
    r = subprocess.run(["make", "-C", d, "seq", "FC=gfortran", "CC=gcc", "FGEN=", "OMP_SWITCH=", f"FOPT={flags}", "LDFLAGS=", "LIBS=-lopenblas",
                        "R_LIBS=-lopenblas", "LIBXCROOT=", "ELPAROOT=", "SCALAPACKROOT=", "FFTWROOT=/usr/", "FFTW_LIB=lib/x86_64-linux-gnu",
                        "FFTW_FOPT=-DFFTW3", "FFTW_LIBS=-lfftw3"], capture_output=True, text=True)
    if r.returncode: raise SystemExit(r.stdout + r.stderr)
    return f"{d}/dstart"

def struct(title, lattice, cell, sites):
    """sites: (name, Z, RMT, R0, positions); equivalent atoms must be grouped correctly."""
    w = [title, f"{lattice:<4}LATTICE,NONEQUIV.ATOMS:{len(sites):3d}", "MODE OF CALC=RELA unit=bohr", "".join(f"{x:10.6f}" for x in cell)]
    for i, (el, z, rmt, r0, pos) in enumerate(sites):
        for m, p in enumerate(pos):
            p = [round(x % 1, 8) % 1 for x in p]
            w.append(f"{'ATOM' if m == 0 else '    '}{-i-1:4d}: X={p[0]:10.8f} Y={p[1]:10.8f} Z={p[2]:10.8f}")
            if m == 0: w.append(f"          MULT={len(pos):2d}          ISPLIT= 8")
        w.append(f"{el:<10} NPT=  781  R0={r0:10.8f} RMT={rmt:10.4f}   Z:{z:5.1f}")
        w += ["LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000", " " * 20 + " 0.0000000 1.0000000 0.0000000",
              " " * 20 + " 0.0000000 0.0000000 1.0000000"]
    w.append("   0      NUMBER OF SYMMETRY OPERATIONS")
    return "\n".join(w) + "\n"

u, zb, yu = 0.305, 0.234, 0.1025
CRYSTALS = {
    "mg_hcp": ("H", (6.06, 6.06, 9.84, 90, 90, 120), [("Mg", 12, 2.5, 1e-4, [(1/3, 2/3, .25), (2/3, 1/3, .75)])]),
    "fe_bcc": ("B", (5.42, 5.42, 5.42, 90, 90, 90), [("Fe", 26, 2.2, 5e-5, [(0, 0, 0)])]),
    "nacl": ("F", (10.66, 10.66, 10.66, 90, 90, 90), [("Na", 11, 2.4, 1e-4, [(0, 0, 0)]), ("Cl", 17, 2.6, 1e-4, [(.5, .5, .5)])]),
    "cscl": ("P", (7.79, 7.79, 7.79, 90, 90, 90), [("Cs", 55, 2.5, 1e-5, [(0, 0, 0)]), ("Cl", 17, 2.5, 1e-4, [(.5, .5, .5)])]),
    "rutile": ("P", (8.68, 8.68, 5.59, 90, 90, 90), [("Ti", 22, 1.9, 5e-5, [(0, 0, 0), (.5, .5, .5)]),
               ("O", 8, 1.7, 1e-4, [(u, u, 0), (-u, -u, 0), (.5 + u, .5 - u, .5), (.5 - u, .5 + u, .5)])]),
    "bi_a7": ("R", (8.59, 8.59, 22.41, 90, 90, 120), [("Bi", 83, 2.5, 5e-6, [(zb, zb, zb), (-zb, -zb, -zb)])]),
    "u_alpha": ("CXY", (5.39, 11.09, 9.36, 90, 90, 90), [("U", 92, 2.5, 5e-6, [(0, yu, .25), (0, -yu, .75)])]),
    "zno_wz": ("H", (6.14, 6.14, 9.84, 90, 90, 120), [("Zn", 30, 1.9, 5e-5, [(1/3, 2/3, 0), (2/3, 1/3, .5)]),
               ("O", 8, 1.65, 1e-4, [(1/3, 2/3, .382), (2/3, 1/3, .882)])]),
    "se_cyz": ("CYZ", (8.2, 7.4, 9.1, 90, 90, 90), [("Se", 34, 2.1, 5e-5, [(.1, .2, .3), (.1, -.2, -.3)]), ("H", 1, 0.7, 1e-4, [(.6, .15, .4), (.6, -.15, -.4)])]),
    "cu_o_cxz": ("CXZ", (8.84, 6.47, 9.65, 90, 90, 99.5), [("Cu", 29, 1.9, 5e-5, [(.1, .2, .3)]), ("O", 8, 1.6, 1e-4, [(.6, .7, .55)])]),
    "tric": ("P", (7.1, 8.3, 9.2, 81, 97, 105), [("Al", 13, 2.0, 1e-4, [(.1, .2, .3)]), ("N", 7, 1.3, 1e-4, [(.6, .7, .55)]), ("K", 19, 2.3, 5e-5, [(.3, .8, .9)])]),
}
LONG = "  0 0  4 0  4 4  6 0  6 4 -3 2  6 2  6 6 -7 2 -7 6  8 0  8 4  8 8 -9 2 -9 6 -9 4 -9 8 10 0 10 4 10 8 10 2 10 6 1010"
# variant: (RKMAX, GMAX or None for the default, or 5 for a value that is ignored)
VARIANTS = [(7.0, 12.0), (5.0, 9.0), (3.0, 7.0), (6.0, None), (4.0, 5.0), (8.0, 14.0)]
CLM = ["clmsum", "clmup", "clmdn"]

def run(cmd, d, timeout=1800):
    try:
        r = subprocess.run(cmd, cwd=d, env=env, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return 1, "timeout"
    return r.returncode, r.stdout + r.stderr

def put(d, name, text):
    os.makedirs(d, exist_ok=True); open(f"{d}/{name}", "w").write(text)

def prepare(job, n):
    """Input files of a case in WORKDIR/job/in. Returns an error message or None."""
    d = f"{work}/{job}/in"; shutil.rmtree(f"{work}/{job}", ignore_errors=True); os.makedirs(d)
    base = job.split("+")[0]
    if base in ("si", "gaas"):
        for f in os.listdir(f"{here}/reference/{base}"):
            e = f.split(".", 1)[1]
            if e in ("struct", "in0", "in1", "in1c", "in2", "in2c", "rsp"): shutil.copy(f"{here}/reference/{base}/{f}", f"{d}/a.{e}")
        return None
    base = job.split("+")[0]
    put(d, "a.struct", struct(base, *CRYSTALS[base]) if base in CRYSTALS else open(f"{work}/structs/{base}.struct").read())
    code, out = run([new, "symmetry", "a"], d)
    if not os.path.exists(f"{d}/a.struct_st"): return "symmetry: " + out.strip()[-200:]
    shutil.copy(f"{d}/a.struct_st", f"{d}/a.struct")
    code, out = run(["instgen_lapw", "-s", "-f", "a", "-up"], d)
    if not os.path.exists(f"{d}/a.inst"): return "no inst: " + out[-200:]
    code, out = run([new, "lstart", "a"], d)   # may warn that an atom is not self-consistent
    if not os.path.exists(f"{d}/a.rsp"): return "lstart: " + out.strip()[-200:]
    rkmax, gmax = VARIANTS[n % len(VARIANTS)]
    lists = open(f"{d}/a.in2_sy").read()
    if "+long" in job: lists = "".join(LONG + "\n" for _ in lists.splitlines())
    put(d, "a.in2", open(f"{d}/a.in2_ls").read() + lists + (f" {gmax:.1f}          GMAX\n" if gmax else "") + "NOFILE        FILE/NOFILE  write recprlist\n" * bool(gmax))
    in1 = open(f"{d}/a.in1_st").read().splitlines(); in1[1] = f"{rkmax:6.2f}" + in1[1][6:]
    put(d, "a.in1", "\n".join(in1) + "\n")
    in0 = open(f"{d}/a.in0_st").read().splitlines()
    if "+order" in job: in0[1] = "NR2V      IFFT 11   (R2V)"
    put(d, "a.in0", "\n".join(in0) + "\n")
    if "+core" in job:
        shutil.copy(f"{d}/a.inc_st", f"{d}/a.inc"); shutil.copy(f"{d}/a.vsp_st", f"{d}/a.vsp")
        code, out = run([new, "lcore", "a"], d)
        if not os.path.exists(f"{d}/a.rsplcore"): return "lcore: " + out.strip()[-200:]
    return None

def case(arg):
    n, job = arg
    problem = prepare(job, n)
    if problem: return job, [problem]
    d = f"{work}/{job}"
    c = "c" if os.path.exists(f"{d}/in/a.in1c") else ""
    runs = [("", "rsp", "clmsum", [])]
    if os.path.exists(f"{d}/in/a.rspup"): runs += [("up", "rspup", "clmup", ["-up"]), ("dn", "rspdn", "clmdn", ["-dn"])]
    if "+core" in job: runs = [("", "rsplcore", "clmsc", ["-lcore"])]
    if "+fft" in job: runs = [("", "rsp", "clmsum", ["-fft"])]
    bad = []
    for spin, rsp, clm, options in runs:
        old, neu = f"{d}/old{spin}", f"{d}/new{spin}"
        for x in (old, neu): shutil.copytree(f"{d}/in", x)
        units = [(5, "indstart"), (6, "outputd" + spin), (13, "in0_std"), (14, "in0"), (15, "in2" + c), (17, "in1" + c), (16, "test"), (20, "struct"),
                 (81, rsp), (51, clm)] + [(4, "fftstop")] * ("-fft" in options)
        put(old, "dstart.def", "".join(f"{u:2d},'a.{e}','unknown','formatted',0\n" for u, e in units))
        c1, o1 = run([f"{work}/fixed_dstart/dstart", "dstart.def"], old)
        c2, o2 = run([new, "dstart", "a", *options], neu)
        if c2 or "ENDS" not in o1 and "FFTSTOP" not in o1:
            bad.append(f"{clm}: original says {o1.strip()[-80:]!r}, new returns {c2}: {o2.strip()[-200:]}"); continue
        for f in ["in0_std"] + [clm] * ("-fft" not in options):
            a, b = (open(f"{x}/a.{f}").read() if os.path.exists(f"{x}/a.{f}") else None for x in (old, neu))
            if a is None or a != b:
                lines = sum(x != y for x, y in zip(a.splitlines(), b.splitlines())) if a and b else -1
                bad.append(f"{f}{spin} differs")
                put(d, f"diff_{f}{spin}", f"{lines} lines differ\n")
        if not bad:
            for x in (old, neu): shutil.rmtree(x)
    if not bad: shutil.rmtree(f"{d}/in")
    return job, bad

def main():
    build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    families = {}
    for s in low: families.setdefault(s.split("_")[0], []).append(s)
    jobs = ["si", "gaas", *CRYSTALS, "nacl+long", "cscl+long", "fe_bcc+long", "nacl+order", "rutile+order", "mg_hcp+fft", "tric+fft", "bi_a7+fft",
            "nacl+core", "rutile+core", "zno_wz+core", "bi_a7+core"]
    jobs += [s for members in families.values() for s in members[:3]] + groups[::9]
    jobs = [j for j in jobs if only in j]
    good = 0; failures = {}
    with ThreadPoolExecutor(6) as pool:
        for job, bad in pool.map(case, enumerate(jobs)):
            good += not bad
            if bad: failures.setdefault("; ".join(bad), []).append(job)
    print(f"dstart: {good} of {len(jobs)} cases identical")
    for what, who in failures.items(): print(f"  {len(who):4d}  {what[:400]}\n        {' '.join(who)[:600]}")
    sys.exit(good != len(jobs))
if __name__ == "__main__": main()
