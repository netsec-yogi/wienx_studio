#!/usr/bin/env python3
"""Compare what lapw2 sets up before it sums the density with the original: compare_alm.py WORKDIR [NAME-FILTER]

Cases and inputs as in compare_fermi.py: potential from `wienx dstart` and `wienx lapw0`, k-points from `wienx kgen`,
eigenvectors from `wienx lapw1` (small matrices), with the variants of case.in1 of compare_atpar.py.

The original is copied to WORKDIR/dump_lapw2 (once for the real and once for the complex version) and given write statements in l2main.F that print with 17 digits
  after ATPAR   cell volume, BR1, BR2, the rotation and translation of every atom of the cell (ROTDEF), and per
                inequivalent atom the numbers of local orbitals, energies, boundary values and norms of the radial
                functions, the local-orbital parameters and coefficients, and every 37th point of all radial
                functions
  after the matching, for the first three k-points and every atom of the cell
                the range of bands that is summed, their energies and weights, and A_lm, B_lm, C_lm of every band
It is built like the other references for exact comparison: -fno-tree-vectorize (DECISIONS.md D-015), charge.f
without OpenMP (D-017), one thread. Every number of the first part must be identical (zeros may differ in sign).
The coefficients must agree within 1e-12 of the largest coefficient of the case: the original sums over the
plane waves with DGEMM/ZGEMM, whose order of summation is not defined (as in D-021).

Third stage: the original runs to its end, with further write statements for the partial charges (XWT1 and the
sums below and above the separation energy), the density of every lattice harmonic on the radial mesh, and the
sums over the cell. These must agree within 1e-12 of the largest number of their block. Then the files:
  case.scf2     the lines from the first :POS on identical (charges, partial charges, :EPL, :EPH, :VZZ, :CHA, :SUM)
  case.clmval   sphere part: same text, numbers within 1e-11 of the largest value of their function or one unit of
                the last digit; interstitial part: the same stars in the same order, coefficients within 1e-11
                of the largest one (they pass through two Fourier transforms, D-019)
Last, `wienx lapw2` runs in the same directory: its case.scf2 and case.weight must be the original's byte for byte,
its case.clmval the text compared before.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_atpar as ap
import compare_coors as cc
import compare_hs as hs
import compare_fermi as fm

work, here, ref, new = ds.work, ds.here, ds.ref, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_alm"
ds.env["OMP_NUM_THREADS"] = "1"
only = sys.argv[2] if len(sys.argv) > 2 else ""
LARGEST = 110
TOLERANCE = 1e-12
PW_TOLERANCE = 1e-11

ATPAR = """     if (jatom.eq.1) then
       write(781,'(a,ES26.17E3)') 'VOL',vol
       write(781,'(3ES26.17E3)') ((br1(idmp,jdmp),jdmp=1,3),idmp=1,3)
       write(781,'(3ES26.17E3)') ((br2(idmp,jdmp),jdmp=1,3),idmp=1,3)
       do kdmp=1,ndif
         write(781,'(4ES26.17E3)') ((rotij(idmp,jdmp,kdmp),jdmp=1,3),tauij(idmp,kdmp),idmp=1,3)
       enddo
     endif
     write(781,'(a,4i6)') 'ATOM',jatom,nlo,nlov,nlon
     do ldmp=0,lmax2n
       write(781,'(a,i4,l2,6ES26.17E3)') 'U',ldmp,lapw(ldmp),el(ldmp),p(ldmp),dp(ldmp),pe(ldmp),dpe(ldmp),pei(ldmp)
       write(781,'(ES26.17E3)') (rrad1(idmp,ldmp),idmp=1,jri(jatom),37),rrad1(jri(jatom),ldmp)
       write(781,'(ES26.17E3)') (rrad2(idmp,ldmp),idmp=1,jri(jatom),37),rrad2(jri(jatom),ldmp)
       write(781,'(ES26.17E3)') (rade1(idmp,ldmp),idmp=1,jri(jatom),37),rade1(jri(jatom),ldmp)
       write(781,'(ES26.17E3)') (rade2(idmp,ldmp),idmp=1,jri(jatom),37),rade2(jri(jatom),ldmp)
     enddo
     do ldmp=0,lomax
       do jdmp=1,ilo(ldmp)
         write(781,'(a,2i4,l2,7ES26.17E3)') 'LO',ldmp,jdmp,loor(jdmp,ldmp),merge(plo(jdmp,ldmp),0d0,loor(jdmp,ldmp)), &
            merge(dplo(jdmp,ldmp),0d0,loor(jdmp,ldmp)),pi12lo(jdmp,ldmp),pe12lo(jdmp,ldmp), &
            alo(ldmp,jdmp),blo(ldmp,jdmp),clo(ldmp,jdmp)
         write(781,'(ES26.17E3)') (pr12lo(jdmp,kdmp,ldmp),kdmp=1,ilo(ldmp))
         write(781,'(ES26.17E3)') (a1lo(idmp,jdmp,ldmp),idmp=1,jri(jatom),37),a1lo(jri(jatom),jdmp,ldmp)
         write(781,'(ES26.17E3)') (b1lo(idmp,jdmp,ldmp),idmp=1,jri(jatom),37),b1lo(jri(jatom),jdmp,ldmp)
       enddo
     enddo
     call get_environment_variable('WIENX_STOP',dmpname)
     if (dmpname(1:5) .eq. 'atpar') then
       if (jatom .eq. nat) then
         close(781)
         call flush(6)
         stop 'ATPAR DUMPED'
       endif
       cycle non_equiv_loop
     endif"""

ALM = """        call get_environment_variable('WIENX_STOP',dmpname)
        if (dmpname(1:3) .eq. 'alm') then
          if (kkk .le. 3) then
            write(781,'(a,6i8)') 'K',jatom,mu,kkk,nemin,nemax,n
            do num=nemin,nemax
              write(781,'(a,i6,2ES26.17E3)') 'B',num,e(num),weight(num)
              do idmp=1,(lmax2n+1)**2
                write(781,'(4ES26.17E3)') alm(idmp,num),blm(idmp,num)
                ldmp=int(sqrt(dble(idmp-1)))
                if (ldmp .le. lomax) then
                  do jdmp=1,ilo(ldmp)
                    write(781,'(2ES26.17E3)') clm(idmp,num,jdmp)
                  enddo
                endif
              enddo
            enddo
          endif
          if (kkk .ge. 3 .and. mu .eq. mult(jatom)) then
            if (jatom .eq. nat) then
              close(781)
              call flush(6)
              stop 'ALM DUMPED'
            endif
            cycle non_equiv_loop
          endif
        endif"""

XWT = """     write(781,'(a,i6)') 'X',jatom
     write(781,'(ES26.17E3)') (xwt1(idmp),idmp=0,21)
     write(781,'(2ES26.17E3)') (xwt1l(idmp),xwtel(idmp),idmp=0,3)
     write(781,'(2ES26.17E3)') (xwt1h(idmp),xwteh(idmp),idmp=0,3)"""
RHO = """         write(781,'(a,2i6)') 'R',jatom,lmmax
         do jdmp=1,lmmax
           write(781,'(ES26.17E3)') (rholm(idmp,jdmp),idmp=1,imax)
         enddo"""
SUMS = """      write(781,'(a,3ES26.17E3)') 'S',xwt,etot,test1"""
MARK = "! wienx dump 3"

def build():
    """The instrumented original: WORKDIR/dump_lapw2/real/SRC_lapw2/lapw2 and .../complex/SRC_lapw2/lapw2c.

    Two copies, because the Makefile deletes all objects when it switches between the real and the complex version.
    """
    plain = "-ffree-form -O2 -fno-tree-vectorize -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch -DFFTW3 -I/usr/include"
    make = ["FC=gfortran", "CC=gcc", "FGEN=", "OMP_SWITCH=-fopenmp", f"FOPT={plain} -fopenmp", "LDFLAGS=-fopenmp", "LIBS=-lopenblas",
            "R_LIBS=-lopenblas", "LIBXCROOT=", "ELPAROOT=", "SCALAPACKROOT=", "FFTWROOT=/usr/", "FFTW_LIB=lib/x86_64-linux-gnu",
            "FFTW_FOPT=-DFFTW3", "FFTW_LIBS=-lfftw3"]
    for target in ("real", "complex"):
        top = f"{work}/dump_lapw2/{target}"; d = f"{top}/SRC_lapw2"
        if not os.path.isdir(d):
            os.makedirs(top, exist_ok=True)
            shutil.copytree(f"{ref}/SRC_lapw2", d, symlinks=True)
            for lib in ("SRC_lib", "SRC_Globals"): os.symlink(f"{ref}/{lib}", f"{top}/{lib}")
            subprocess.run(["make", "-C", d, "clean"], capture_output=True)
            for f in (".real", ".complex", ".sequential", ".parallel"):
                if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
            # charge.f without OpenMP (D-017), whenever make compiles it
            m = f"{d}/Makefile"
            if os.path.islink(m): raise SystemExit("Makefile is a link")
            text = open(m).read() + "\ncharge.o: charge.f\n\t$(FORT) $(filter-out -fopenmp,$(FFLAGS)) -c charge.f\n"
            os.chmod(m, 0o644); open(m, "w").write(text)
        p = f"{d}/l2main.F"
        if os.path.islink(p): raise SystemExit("l2main.F is a link")
        src = open(p).read().split("\n")
        if MARK not in src:
            src = open(f"{ref}/SRC_lapw2/l2main.F").read().split("\n") + [MARK]
            i = next(k for k, l in enumerate(src) if l.strip() == "998     CONTINUE")
            src[i + 1:i + 1] = XWT.split("\n")
            i = next(k for k, l in enumerate(src) if l.strip() == "call WriteEFG(JATOM,LMMAX,IMAX)")
            src[i:i] = RHO.split("\n")
            i = next(k for k, l in enumerate(src) if l.strip().startswith("WRITE(6,881)  XWT"))
            src[i:i] = SUMS.split("\n")
            i = next(k for k, l in enumerate(src) if l.strip().lower().startswith("call atpar (rel,nat,jatom"))
            src[i + 1:i + 1] = ATPAR.split("\n")
            i = next(k for k, l in enumerate(src) if l.startswith("!... Umspeichern von H_ALM auf ALM"))
            src[i:i] = ALM.split("\n")
            i = next(k for k, l in enumerate(src) if l.strip() == "IMPLICIT REAL*8 (A-H,O-Z)")
            src[i + 1:i + 1] = ["  character*80 dmpname"]
            os.chmod(p, 0o644); open(p, "w").write("\n".join(src))
        r = subprocess.run(["make", "-C", d, target, *make], capture_output=True, text=True)
        if r.returncode: raise SystemExit(r.stdout[-3000:] + r.stderr[-3000:])
        if "-fopenmp -c charge.f" in r.stdout or (" charge.f" in r.stdout and "-fopenmp" in next(l for l in r.stdout.splitlines() if " charge.f" in l)):
            raise SystemExit("charge.f was compiled with OpenMP")

def original(complex_):
    return f"{work}/dump_lapw2/complex/SRC_lapw2/lapw2c" if complex_ else f"{work}/dump_lapw2/real/SRC_lapw2/lapw2"

def prepare(job, n, largest=LARGEST):
    """Inputs up to case.vector in WORKDIR/job/in. Returns (error, refusal, complex)."""
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return problem, None, False
    ap.variant(d, options)
    problem = ap.potential(d)
    if problem: return problem, None, False
    complex_ = not hs.inversion(f"{d}/a.struct")
    code, out = ds.run([new, "kgen", "a", *fm.MESHES[n % len(fm.MESHES)]], d)
    if code: return "kgen: " + out.strip()[-200:], None, False
    for attempt in range(6):
        r = subprocess.run([cc.dump, "a"], cwd=d, env=ds.env, capture_output=True, text=True)
        nv = next((int(l.split()[1]) for l in r.stdout.splitlines() if l.startswith("K ")), 0)
        if nv <= largest: break
        in1 = open(f"{d}/a.in1").read().splitlines()
        in1[1] = f"{max(float(in1[1][:6]) * (0.9 * largest / nv) ** (1 / 3), 1.0):6.2f}" + in1[1][6:]
        ds.put(d, "a.in1", "\n".join(in1) + "\n")
    shutil.copy(f"{d}/a.in1", f"{d}/a.in1c")
    code, out = ds.run([new, "lapw1", "a"] + ["-c"] * complex_, d)
    if code: return None, "lapw1 refuses: " + out.strip()[-120:], complex_
    ds.put(d, "lapw2.def", "".join(f"{u:2d},'a.{e}','{s}','{f}',{r}\n" for u, e, s, f, r in fm.UNITS))
    if not os.path.exists(f"{d}/a.in2"): shutil.copy(f"{d}/a.in2c", f"{d}/a.in2")
    shutil.copy(f"{d}/a.in2", f"{d}/a.in2c")
    return None, None, complex_

def differences(a, b):
    if len(a) != len(b): return f"dump has {len(a)} tokens, ours {len(b)}"
    bad = [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
    if not bad: return None
    worst = max((abs(x - y) / max(abs(x), abs(y)) for _, x, y in bad if isinstance(x, float) and isinstance(y, float)), default=-1)
    return f"{len(bad)} of {len(a)} items differ, largest relative difference {worst:.1e}, first {bad[0]}"

def case(arg):
    n, job = arg
    problem, refusal, complex_ = prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem
    if refusal: return job, None, refusal
    exe = original(complex_)
    if os.path.exists(f"{d}/fort.781"): os.remove(f"{d}/fort.781")
    r1 = subprocess.run([exe, "lapw2.def"], cwd=d, env=dict(ds.env, WIENX_STOP="atpar"), capture_output=True, text=True)
    r2 = subprocess.run([dump, "a"] + ["-c"] * complex_, cwd=d, env=ds.env, capture_output=True, text=True)
    stopped = "ATPAR DUMPED" in r1.stdout + r1.stderr
    if not stopped and r2.returncode: return job, None, "refused by both: " + r2.stderr.strip()[-120:]
    if not stopped: return job, f"original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode: return job, f"new: {r2.stderr.strip()[-250:]}"
    a = ap.ds_tokens(open(f"{d}/fort.781").read()); b = ap.ds_tokens(r2.stdout)
    problem = differences(a, b)
    if problem:
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        return job, problem
    # second stage: the bands that are summed and their coefficients in every sphere, first three k-points
    os.remove(f"{d}/fort.781")
    r1 = subprocess.run([exe, "lapw2.def"], cwd=d, env=dict(ds.env, WIENX_STOP="alm"), capture_output=True, text=True)
    r2 = subprocess.run([dump, "a", "--alm"] + ["-c"] * complex_, cwd=d, env=ds.env, capture_output=True, text=True)
    if "ALM DUMPED" not in r1.stdout + r1.stderr and r1.returncode:
        if r2.returncode: return job, None, "density refused by both: " + r2.stderr.strip()[-120:]
        return job, f"alm: original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode: return job, f"alm: new: {r2.stderr.strip()[-250:]}"
    x = ap.ds_tokens(open(f"{d}/fort.781").read()); y = ap.ds_tokens(r2.stdout)
    if len(x) != len(y) or any(isinstance(u, str) != isinstance(v, str) or (isinstance(u, str) and u != v) for u, v in zip(x, y)):
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        return job, f"alm: dump has {len(x)} tokens, ours {len(y)}, or the labels differ"
    start = next((i for i, u in enumerate(x) if u == "K"), len(x))
    scale = max((abs(u) for u in x[start:] if isinstance(u, float)), default=1.0)
    worst = max((abs(u - v) for u, v in zip(x[start:], y[start:]) if isinstance(u, float)), default=0.0) / scale
    if worst > TOLERANCE or differences(x[:start], y[:start]):
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        k = next(i for i, (u, v) in enumerate(zip(x, y)) if isinstance(u, float) and abs(u - v) > TOLERANCE * scale)
        return job, f"alm: largest difference {worst:.1e} of the largest coefficient {scale:.3g}; first at token {k}: {x[k]} {y[k]}"
    # third stage: the density in the spheres, the partial charges, and the files (the original runs to its end)
    os.remove(f"{d}/fort.781")
    r1 = subprocess.run([exe, "lapw2.def"], cwd=d, env=ds.env, capture_output=True, text=True)
    r2 = subprocess.run([dump, "a", "--rho"] + ["-c"] * complex_, cwd=d, env=ds.env, capture_output=True, text=True)
    if "LAPW2 END" not in r1.stdout + r1.stderr:
        if r2.returncode: return job, None, "density refused by both: " + r2.stderr.strip()[-120:]
        return job, f"rho: original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode: return job, f"rho: new: {r2.stderr.strip()[-250:]}"
    ours, rest = r2.stdout.split("=== scf2\n"); scf, clm = rest.split("=== clmval\n")
    for f, text in (("dump", ours), ("scf2", scf), ("clmval", clm)): open(f"{work}/{job}/ours.{f}", "w").write(text)
    problem, numbers, worst_rho = blocks(ap.ds_tokens(open(f"{d}/fort.781").read()), ap.ds_tokens(ours))
    if problem: return job, "rho: " + problem
    theirs = open(f"{d}/a.scf2").read()
    theirs = theirs[theirs.find("\n:POS001"):]
    if theirs != scf:
        u, v = theirs.splitlines(), scf.splitlines()
        first = next(((p, q) for p, q in zip(u, v) if p != q), ("", ""))
        return job, f"rho: case.scf2 differs in {sum(p != q for p, q in zip(u, v))} of {len(u)}/{len(v)} lines, first {first}"
    whole = open(f"{d}/a.clmval").read()
    cut = whole.find("    VALENCE CHARGE DENSITY IN INTERSTITIAL"); cut2 = clm.find("    VALENCE CHARGE DENSITY IN INTERSTITIAL")
    theirs = whole[:cut]
    problem = clm_text(theirs, clm[:cut2])
    if problem: return job, "rho: case.clmval: " + problem
    problem, stars, worst_pw = plane_waves(whole[cut:], clm[cut2:])
    if problem: return job, "interstitial: " + problem
    # the command itself: it must write what the original wrote and what was compared above
    scf_file, weight = open(f"{d}/a.scf2").read(), open(f"{d}/a.weight").read()
    code, out = ds.run([new, "lapw2", "a"] + ["-c"] * complex_, d)
    if code: return job, "wienx lapw2: " + out.strip()[-250:]
    if open(f"{d}/a.scf2").read() != scf_file: return job, "wienx lapw2: case.scf2 is not the file of the original"
    if open(f"{d}/a.weight").read() != weight: return job, "wienx lapw2: case.weight is not the file of the original"
    if open(f"{d}/a.clmval").read() != clm: return job, "wienx lapw2: case.clmval is not the text compared"
    shutil.rmtree(f"{work}/{job}")
    return job, None, (len(a), complex_, len(x) - start, worst, numbers, worst_rho, theirs.count("\n"), scf.count("\n"), stars, worst_pw)

def plane_waves(a, b):
    """The interstitial part of case.clmval: the same stars in the same order, coefficients within PW_TOLERANCE of
    the largest coefficient."""
    u, v = a.splitlines(), b.splitlines()
    if len(u) != len(v): return f"{len(u)} lines against {len(v)}", 0, 0
    if u[:3] != v[:3]: return f"head {u[:3]} against {v[:3]}", 0, 0
    def split(l): return l[:18], float(l[18:37]), float(l[37:56])
    rows = [(split(p), split(q)) for p, q in zip(u[3:], v[3:])]
    scale = max(abs(complex(p[1], p[2])) for p, _ in rows)
    worst = 0.0
    for n, (p, q) in enumerate(rows):
        if p[0] != q[0]: return f"star {n + 1}: {p[0]} against {q[0]}", 0, 0
        diff = abs(complex(p[1], p[2]) - complex(q[1], q[2])) / scale
        worst = max(worst, diff)
        if diff > PW_TOLERANCE: return f"star {n + 1} ({p[0].split()}): {p[1:]} against {q[1:]}, {diff:.1e} of the largest coefficient", 0, 0
    return None, len(rows), worst

def blocks(a, b):
    """Compare two dumps block by block (a block starts at a label): labels and integers exactly, real numbers
    within TOLERANCE of the largest number of the block."""
    if len(a) != len(b): return f"dump has {len(a)} tokens, ours {len(b)}", 0, 0
    worst, i, count = 0.0, 0, 0
    while i < len(a):
        j = i + 1
        while j < len(a) and not isinstance(a[j], str): j += 1
        if a[i] != b[i]: return f"label {a[i]} against {b[i]}", 0, 0
        scale = max((abs(u) for u in a[i + 1:j]), default=1.0) or 1.0
        for k in range(i + 1, j):
            if isinstance(b[k], str): return "a label where a number is expected", 0, 0
            diff = abs(a[k] - b[k]) / scale
            if a[i] in ("X", "R", "S"): worst = max(worst, diff); count += 1
            if diff > TOLERANCE: return f"block {a[i]} at token {k}: {a[k]} against {b[k]}, {diff:.1e} of the largest number of the block", 0, 0
        i = j
    return None, count, worst

def clm_text(a, b):
    """The sphere part of case.clmval: the same text; numbers within 1e-11 of the largest of their function, or
    one unit of the last printed digit."""
    u, v = a.splitlines(), b.splitlines()
    if len(u) != len(v): return f"{len(u)} lines against {len(v)}"
    scale, start = 0.0, 0
    def fields(l): return [float(l[3 + 19 * k:22 + 19 * k]) for k in range((len(l) - 3) // 19)]
    for n, (p, q) in enumerate(zip(u, v)):
        if "CLM(R) FOR L" in p:
            m = n + 2
            vals = []
            while m < len(u) and u[m].strip(): vals += fields(u[m]); m += 1
            scale = max(abs(x) for x in vals)
        if p == q: continue
        if "E" not in p or len(p) != len(q): return f"line {n + 1}: {p!r} against {q!r}"
        for x, y in zip(fields(p), fields(q)):
            if abs(x - y) > 1e-11 * scale + 2e-12 * abs(x): return f"line {n + 1}: {x} against {y} (largest value of the function {scale})"
    return None

def jobs():
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    crystals = list(ds.CRYSTALS)
    out = ["si", "gaas", *crystals, *[c + "+lo" for c in crystals[::2]], *[c + "+hdlo" for c in crystals[1::3]],
           *[c + "+lapw" for c in crystals[2::3]], *[c + "+nrel" for c in crystals[::5]], *low[::3], *groups[::6]]
    return [j for j in out if only in j]

def main():
    build()
    todo = jobs()
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(todo)):
            if result[1]: failures.append(result[:2])
            elif isinstance(result[2], str): refused.append((result[0], result[2]))
            else: good.append(result)
    print(f"setup of lapw2 (lattice, rotations, radial functions): {len(good)} of {len(todo) - len(refused)} cases identical to the original "
          f"({sum(g[2][0] for g in good)} numbers, {sum(g[2][1] for g in good)} cases complex)")
    print(f"matching coefficients A_lm, B_lm, C_lm: {sum(g[2][2] for g in good)} numbers, largest difference "
          f"{max((g[2][3] for g in good), default=0):.1e} of the largest coefficient of the case")
    print(f"density in the spheres and partial charges: {sum(g[2][4] for g in good)} numbers, largest difference "
          f"{max((g[2][5] for g in good), default=0):.1e} of the largest of their block; sphere part of case.clmval "
          f"({sum(g[2][6] for g in good)} lines) within tolerance, atom lines of case.scf2 ({sum(g[2][7] for g in good)}) identical")
    print(f"wienx lapw2: case.scf2 and case.weight identical to the original's in {len(good)} cases, case.clmval the text compared above")
    print(f"interstitial density: {sum(g[2][8] for g in good)} stars in the same order, coefficients within "
          f"{max((g[2][9] for g in good), default=0):.1e} of the largest of the case")
    for job, why in refused: print(f"  not compared: {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:400]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
