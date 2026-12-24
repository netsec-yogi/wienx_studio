#!/usr/bin/env python3
"""Compare lstart and lcore with the original on every element: compare_atoms.py WORKDIR

lstart: inputs from instgen_lapw, all functionals, several meshes, spin states, core criteria and options.
lcore:  runs on the lstart potentials with an invented l = 1 potential, plus the reference SCF cases.
All files must be byte-identical, except outputc, whose numbers are compared, and the core stress tensor of
nonrelativistic calculations in scfc, which is not migrated. For kinetic energy densities the original is rebuilt in WORKDIR with a corrected
index in resld.f (see docs/NUMERICAL_ALGORITHMS.md), so that they can be compared as well.
"""
import math, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here))
ref = f"{root}/wienx/.reference"; new = f"{root}/wienx/target/release/wienx"
work = os.path.abspath(sys.argv[1]); os.makedirs(work, exist_ok=True)
env = dict(os.environ, WIENROOT=f"{ref}/wienroot", PATH=f"{ref}/wienroot:" + os.environ["PATH"], SCRATCH="./", EDITOR="cat")

ELEMENTS = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr
Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb
Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr""".split()

def build(program):
    d = f"{work}/fixed_{program}"
    if not os.path.isdir(d): shutil.copytree(f"{ref}/SRC_{program}", d)
    p = f"{d}/resld.f"
    if os.path.islink(p): raise SystemExit("resld.f is a link")
    text = re.sub(r"(DD[PQ]_DR\(J\) *= *DE[PQ]\(I\))/DR\(I\)", r"\1/DR(J)", open(p).read())
    os.chmod(p, 0o644); open(p, "w").write(text)
    flags = "-ffree-form -O2 -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch"
    r = subprocess.run(["make", "-C", d, "FC=gfortran", "FGEN=", "OMP_SWITCH=", f"FOPT={flags}", "LDFLAGS=", "LIBS=-lopenblas", "R_LIBS=-lopenblas"],
                       capture_output=True, text=True)
    if r.returncode: raise SystemExit(r.stdout + r.stderr)
    return f"{d}/{program}"

def crystal(atoms):
    """Struct file with one atom of each (z, npt, r0, rmt), without symmetry."""
    parts = [struct(z, ELEMENTS[z - 1], npt, r0, rmt).splitlines() for z, npt, r0, rmt in atoms]
    head = parts[0][:4]; head[1] = f"{head[1][:27]}{len(atoms):3d}"
    w = head + [l for p in parts for l in p[4:10]] + parts[0][10:]
    for n in range(len(atoms)): w[4 + 6 * n] = f"ATOM{-n - 1:4d}: X=0.00000000 Y=0.00000000 Z={n / len(atoms):10.8f}"
    return "\n".join(w) + "\n"

def struct(z, name, npt, r0, rmt, mode="RELA", mult=1):
    pos = [(0, 0, 0), (.5, .5, .5)][:mult]
    w = [name, f"P   LATTICE,NONEQUIV.ATOMS:{1:3d}", f"MODE OF CALC={mode} unit=bohr", "".join(f"{x:10.6f}" for x in (8, 8, 8, 90, 90, 90))]
    for i, p in enumerate(pos):
        w.append(f"{'ATOM' if i == 0 else '    '}{-1:4d}: X={p[0]:10.8f} Y={p[1]:10.8f} Z={p[2]:10.8f}")
        if i == 0: w.append(f"          MULT={mult:2d}          ISPLIT= 8")
    w.append(f"{name:<10} NPT={npt:5d}  R0={r0:.8f} RMT={rmt:10.5f}   Z:{z:10.5f}")
    w += [f"{'LOCAL ROT MATRIX:' if i == 0 else '':20}" + "".join(f"{float(i == j):10.7f}" for j in range(3)) for i in range(3)]
    w.append(f"{mult:4d}      NUMBER OF SYMMETRY OPERATIONS")
    for n in range(mult):
        w += ["".join(f"{int(i == j):2d}" for j in range(3)) + f"{.5 * n:11.8f}" for i in range(3)] + [f"{n + 1:8d}"]
    return "\n".join(w) + "\n"

def run(cmd, d, text=None):
    r = subprocess.run(cmd, cwd=d, env=env, input=text or "", capture_output=True, text=True, timeout=30)
    return r.returncode, r.stdout + r.stderr

def put(d, name, text):
    os.makedirs(d, exist_ok=True); open(f"{d}/{name}", "w").write(text)

def same_table(old, new):
    """Tables of shells agree, except where the original prints T for a core state it reclassifies one line later."""
    if len(old) != len(new): return False
    pairs = list(zip(old, new))
    return all(a == b or (a[:-1] == b[:-1] and a[-1:] + b[-1:] == "TF" and a[4:5] == "*" and i + 1 < len(new) and new[i + 1][-1:] == "F")
               for i, (a, b) in enumerate(pairs))

def compare(old, neu, files):
    bad = []
    for f in files:
        a, b = (open(f"{d}/{f}").read() if os.path.exists(f"{d}/{f}") else None for d in (old, neu))
        if a is None or a != b: bad.append(f)
    return bad

LSTART = "outputst vsp_st vspdn_st potup potdn rspup rspdn rsp sigma rsigma in0_st in1_st in2_ls inc_st inm_st inm_restart_st inq_st".split()
UNITS = [(3, "outputst"), (11, "vsp_st"), (12, "vspdn_st"), (13, "sigma"), (4, "inq_st"), (14, "in0_st"), (15, "in1_st"), (16, "inc_st"), (17, "in2_ls"),
         (18, "inm_st"), (19, "inm_restart_st"), (20, "struct"), (81, "rspup"), (82, "rspdn"), (83, "rsp"), (94, "rsigma"), (31, "sptup"),
         (32, "sptdn"), (41, "potup"), (42, "potdn"), (84, "tspup"), (85, "tspdn"), (86, "tsp")]

def summary(text):
    """Screen output from the first atom on, without the time and end messages of the scripts."""
    lines = text.splitlines()
    start = next((i for i, l in enumerate(lines) if l.startswith("Atomic conf") or "WARNING" in l or "NE IZ" in l), len(lines))
    return [l.rstrip() for l in lines[start:] if l.strip() and not l.startswith("STOP")]

CRYSTALS = {"cuprate": [(57, 781, 1e-5, 2.4), (29, 781, 5e-5, 1.9), (8, 781, 1e-4, 1.6), (8, 581, 1e-4, 1.5)],
            "mixed": [(1, 381, 1e-4, .6), (6, 781, 1e-4, 1.05), (92, 781, 5e-6, 2.5), (9, 640, 1e-4, 1.8), (26, 781, 1e-4, 2.1), (26, 781, 5e-5, 1.3)]}

def lstart(job):
    if isinstance(job, str):
        xc, ecut, options, spin, name = "PBE", -6.0, (), "-up", job
        old, neu = f"{work}/{job}_lstart/old", f"{work}/{job}_lstart/new"
        put(old, "a.struct", crystal(CRYSTALS[job]) if job in CRYSTALS else open(f"{here}/reference/{job}/{job}.struct").read())
    else:
        z, tag, npt, r0, rmt, xc, ecut, options, spin, mode, mult = job
        name = ELEMENTS[z - 1]; old, neu = f"{work}/{name}_{tag}/old", f"{work}/{name}_{tag}/new"
        put(old, "a.struct", struct(z, name, npt, r0, rmt, mode, mult))
    code, out = run(["instgen_lapw", "-s", "-f", "a", spin], old)
    if not os.path.exists(f"{old}/a.inst"): return job, ["no inst: " + out], ""
    if "watson" in options:
        t = open(f"{old}/a.inst").read().splitlines(); t[0] = f"{name:4}Wats"; t.insert(1, "2.5 1.0"); put(old, "a.inst", "\n".join(t) + "\n")
    if "pratt" in options:
        t = open(f"{old}/a.inst").read().splitlines(); t[0] = f"{name:4}PRAT"; t.insert(1, "0.15"); put(old, "a.inst", "\n".join(t) + "\n")
    os.makedirs(neu, exist_ok=True)
    for f in ("a.struct", "a.inst"): shutil.copy(f"{old}/{f}", neu)
    if "-sigma" in options: put(old, "a.inst", "".join(l.replace(" N", " P", 1) for l in open(f"{old}/a.inst")))
    lines = [f"{u},'a.{e}','unknown','formatted'" for u, e in UNITS]
    if "-hdlo" in options: lines.append("21,'a.hdlo','unknown','formatted'")
    put(old, "lstart.def", "\n".join(lines + ["5,'a.inst','old','formatted'"]) + "\n")
    c1, o1 = run([f"{work}/fixed_lstart/lstart", "lstart.def"], old, f"{xc}\n{ecut}\n")
    c2, o2 = run([new, "lstart", "a", "-xc", xc, "-ecut", str(ecut), "-tau", *(o for o in options if o[0] == "-")], neu)
    failed = "NSTOP=" in open(f"{old}/a.outputst").read()
    if failed or c2: return job, [f"original {'fails' if failed else 'works'}, new returns {c2}: {o2.strip()}"], o1
    bad = compare(old, neu, ["a." + e for e in LSTART + ["tspup", "tspdn", "tsp"]])
    if "a.outputst" in bad and same_table(*(open(f"{d}/a.outputst").read().splitlines() for d in (old, neu))): bad.remove("a.outputst")
    if not same_table(summary(o1), summary(o2)): bad.append("screen output")
    return job, bad, o1

def vns(npt, r0, rmt, big):
    """l = 1, 2 and 4 components that grow outward."""
    dx = math.log(rmt / r0) / (npt - 1); r = [r0 * math.exp(i * dx) for i in range(npt)]
    w = ["     TOTAL NONSPHERICAL POTENTIAL OF MT-SPHERES", "     NORM  OF VLM(R) = VLM(R)", "", "   ATOMNUMBER =  1", "   NUMBER OF LM  5", "", ""]
    for l, m, a in ((1, 0, .1), (1, 1, -.02), (-1, 1, .05 * big), (2, 0, .3), (4, 4, .2)):
        v = [a * (x ** abs(l) - .2 * x ** (abs(l) + 2)) for x in r]
        w += [f"   VLM(R) FOR L{l:3d}   M={m:2d}", ""]
        w += ["   " + "".join(f"{x:19.12E}" for x in v[i:i + 4]) for i in range(0, npt, 4)] + ["", ""]
    return "\n".join(w + [""] * 4) + "\n"

LCORE = "scfc clmcor rsplcore lcorepot corewf taucor vrespcor".split()

def core(job):
    """lcore on the files of an lstart run, or of a reference case (job is its name)."""
    if isinstance(job, str):
        d, case, spin, weight, src = f"{work}/{job}_core", job, "", [], f"{here}/reference/{job}"
        files = {e: open(f"{src}/{job}.{e}").read() for e in ("struct", "inc", "vsp", "vns")}
    else:
        (z, tag, npt, r0, rmt, *_), case = job, "a"
        d = f"{work}/{ELEMENTS[z - 1]}_{tag}/core"; src = f"{work}/{ELEMENTS[z - 1]}_{tag}/new"
        spin = "up" if z % 3 == 1 else "dn" if z % 3 == 2 else ""; weight = [[], ["-gllb"], ["-deltagllb"]][z % 4 % 3]
        inc = open(f"{src}/a.inc_st").read().splitlines()
        inc[0] = f"{inc[0][:2]}{(z % 5) * .2:5.2f}{z % 7 // 6:3d}{inc[0][10:]}"
        vsp = open(f"{src}/a.vsp_st").read().split("\n", 1)
        files = dict(struct=open(f"{src}/a.struct").read(), inc="\n".join(inc) + "\n", scf2=f":GAP (global)   : {.25:9.6f} Ry\n:FER  : F E R M I - ENERGY(TETRAH.M.)=   {.4123456:9.7f}\n",
                     vsp=f"{vsp[0]:50}{z % 40:2d}\n{vsp[1]}", vns=vns(npt, r0, rmt, 20 if z % 2 else 1))
    files["vsp" + spin], files["vns" + spin] = files.pop("vsp"), files.pop("vns")
    if "scf2" in files: files["scf2" + spin] = files.pop("scf2")
    for side in ("old", "new"):
        for e, t in files.items(): put(f"{d}/{side}", f"{case}.{e}", t)
    units = [(5, "inc"), (6, "outputc" + spin), (8, "vsp" + spin), (9, "clmcor" + spin), (19, "vns" + spin), (20, "struct"), (21, "scfc" + spin),
             (29, "corewf" + spin), (67, "lcorepot" + spin), (83, "rsplcore" + spin)]
    if weight: units += [(35 if weight == ["-gllb"] else 36, "gllb"), (37, "scf2" + spin)]
    units += [(28, "vrespcor" + spin), (82, "taucor" + spin)]
    put(f"{d}/old", "lcore.def", "".join(f"{u},'{case}.{e}','unknown','formatted',0\n" for u, e in units))
    c1, o1 = run([f"{work}/fixed_lcore/lcore", "lcore.def"], f"{d}/old")
    c2, o2 = run([new, "lcore", case, "-tau", "-vresp", *weight, *(["-" + spin] if spin else [])], f"{d}/new")
    if "CORE  END" not in o1 or c2: return job, [f"original: {o1.strip()[-200:]}; new returns {c2}: {o2.strip()}"], o1
    bad = compare(f"{d}/old", f"{d}/new", [f"{case}.{e}{spin}" for e in LCORE])
    # The core part of the stress tensor, printed for nonrelativistic calculations, is not migrated.
    f = f"{case}.scfc{spin}"
    if f in bad and not isinstance(job, str) and "NREL" in job:
        old = open(f"{d}/old/{f}").read()
        if old.partition("\n  TOTAL CORE CORRECTION STRESS")[0].rstrip() == open(f"{d}/new/{f}").read().rstrip(): bad.remove(f)
    # Energies, moments and overlaps in the report.
    pick = lambda side: [l.rstrip() for l in open(f"{d}/{side}/{case}.outputc{spin}") if re.match(r" {1,2}\d[SPDFG][ *] +-?\d\.\d{7}E|^ {34}\d", l)]
    if [l.replace("-0.0000000", " 0.0000000") for l in pick("old")] != [l.replace("-0.0000000", " 0.0000000") for l in pick("new")] : bad.append("outputc")
    return job, bad, o1

def main():
    build("lstart"); build("lcore")
    jobs = []
    for z in range(1, len(ELEMENTS) + 1):
        r0 = 1e-4 if z <= 18 else 5e-5 if z <= 36 else 1e-5 if z <= 71 else 5e-6
        rmt = 0.9 if z == 1 else 1.05 if z == 6 else 2.3 if z > 20 else 1.7
        base = dict(npt=781, r0=r0, rmt=rmt, xc="PBE", ecut=-6.0, options=(), spin="-up", mode="RELA", mult=1)
        variants = dict(
            std={}, lda=dict(xc="LDA", spin="-dn", options=("-sigma",)), wc=dict(xc="WC", npt=581, ecut=-8.0, mult=2),
            sol=dict(xc="PBESOL", npt=640, rmt=rmt * 1.2, ecut=.98, spin="-nm", options=("-hdlo",)),
            nrel=dict(mode="NREL", npt=381, r0=1e-4, ecut=-2.0, options=("pratt",) if z % 4 == 0 else ("watson",) if z % 4 == 2 else ()))
        for tag, change in variants.items():
            v = {**base, **change}
            jobs.append((z, tag, *(v[k] for k in ("npt", "r0", "rmt", "xc", "ecut", "options", "spin", "mode", "mult"))))
    total = 0
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 2) - 4)) as pool:
        for title, f, work_list in (("lstart", lstart, ["si", "gaas", *CRYSTALS, *jobs]), ("lcore", core, ["si", "gaas", *jobs])):
            groups = {}; good = 0
            for job, bad, _ in pool.map(f, work_list):
                good += not bad
                if bad: groups.setdefault("; ".join(bad), []).append(job if isinstance(job, str) else f"{ELEMENTS[job[0] - 1]}_{job[1]}")
            print(f"{title}: {good} of {len(work_list)} identical")
            for what, who in groups.items(): print(f"  {len(who):4d}  {what[:300]}\n        {' '.join(who)[:600]}")
            total += len(work_list) - good
    sys.exit(total > 0)
main()
