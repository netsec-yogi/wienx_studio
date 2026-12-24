#!/usr/bin/env python3
"""Compare the Coulomb potential (first stage of lapw0) with the original: compare_coulomb.py WORKDIR [NAME-FILTER]

Cases are those of compare_dstart.py: the reference SCF cases, real crystals of every lattice type and the
synthetic structures. The density is the starting density of `wienx dstart` (validated separately); variants
change NCON, charge the cell and use long LM lists.

The original is copied to WORKDIR/dump_lapw0 and given write statements that print, with 17 digits, the
multipole moments (QQ, QQNEW), the plane-wave coefficients (POTK), the surface values (CVOUT) and the potential
at every radial point of every harmonic (V). Its main program is built with -fno-tree-vectorize (see DECISIONS.md
D-015) and it runs on one thread: with more, its sums over plane waves are OpenMP reductions whose rounding
depends on the number of threads and on scheduling. The integration routine charge.f is compiled without OpenMP,
because its "omp simd" reduction otherwise sums in as many interleaved lanes as the compiler's vectors have
(DECISIONS.md D-017). Every number must be identical, signs of zeros included,
and so must the file case.vcoul that the original writes with R2V and `wienx coulomb` writes.

Most cases run the original with the switch COUL, which stops after the Coulomb potential; cases marked +tot
run it to the end (their dump is written at the same place).
"""
import math, os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
from compare_dump import tokens

work, here, ref, new = ds.work, ds.here, ds.ref, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_coulomb"
ds.env["OMP_NUM_THREADS"] = "1"   # the original sums plane waves in OpenMP reductions: its last digits depend on the threads
only = sys.argv[2] if len(sys.argv) > 2 else ""

IN_LOOP = """          write(777,'(a,3i6)') 'CVOUT',jatom,LLMM,JRJ
          do lm1=1,LLMM
            write(777,'(2ES26.17E3)') CVOUT(lm1)
          enddo
          do lm1=1,LLMM
            write(777,'(a,3i6)') 'V',jatom,lm(1,lm1,jatom),lm(2,lm1,jatom)
            write(777,'(ES26.17E3)') (V(irad,lm1,jatom),irad=1,JRJ)
          enddo"""
AFTER_LOOP = """      do jatom=1,nat
        llmm=LMMTMX(jatom)
        write(777,'(a,2i6)') 'QQ',jatom,llmm
        do lm1=1,llmm
          write(777,'(2i4,2ES26.17E3)') LMMULT(1,lm1,jatom),LMMULT(2,lm1,jatom),QQ(lm1,jatom)
        enddo
        IF(IATNR(JATOM).GT.0) llmm=LMMAX1(jatom)
        write(777,'(a,2i6)') 'QQNEW',jatom,llmm
        do lm1=1,llmm
          write(777,'(2i4,2ES26.17E3)') LMMULT(1,lm1,jatom),LMMULT(2,lm1,jatom),QQNEW(lm1,jatom)
        enddo
      enddo
      write(777,'(a,i10)') 'POTK',nkk
      do j=1,nkk
        write(777,'(2ES26.17E3)') potk(j)
      enddo
      close(777)"""
MESH_DUMP = """      write(779,'(a,4i8)') 'VKXC',nkk,iff1,iff2,iff3
      do j=1,nkk
        write(779,'(4ES26.17E3)') vkvxc(j,1),vkexc(j,1)
      enddo
      close(779)"""
ENERGY_DUMP = """      write(780,'(a)') 'ENERGY'
      write(780,'(ES26.17E3)') ekvol1,ekinint,excint,etotal,ekin,exc2,etot_bg
      close(780)"""
XC_DUMP = """      write(778,'(a,3i6)') 'XC',jatom,lmmax(jatom),npt1
      do lm1=1,lmmax(jatom)
        write(778,'(a,2i6)') 'VXC',lm(1,lm1,jatom),lm(2,lm1,jatom)
        write(778,'(2ES26.17E3)') (vxc(ir,lm1,jatom,1),exc(ir,lm1,jatom,1),ir=1,jri(jatom))
      enddo
      write(778,'(a,2ES26.17E3)') 'SIGMA',sigmaj(1),sigmaj(2)"""
UNITS = [(3, "rhopw"), (4, "inm"), (5, "in0"), (6, "output0"), (7, "vorbup"), (8, "clmsum"), (9, "vtotal"), (10, "vcoul"), (11, "r2v"),
         (12, "clmup"), (13, "clmdn"), (14, "mbjmix"), (15, "r2v2"), (16, "vsp"), (17, "vspdn"), (18, "vns"), (19, "vnsdn"), (20, "struct"),
         (21, "scf0"), (28, "vrespsum"), (29, "vrespup"), (30, "vrespdn"), (38, "tausum"), (39, "tauup"), (40, "taudn"), (50, "eeceup"),
         (51, "eecedn"), (62, "grr"), (64, "r2v_nonloc"), (88, "vlapl"), (89, "vlapldn"), (91, "vtau")]

def build():
    top = f"{work}/dump_lapw0"; d = f"{top}/SRC_lapw0"
    if not os.path.isdir(d):
        os.makedirs(top, exist_ok=True)
        shutil.copytree(f"{ref}/SRC_lapw0", d, symlinks=True)
        for lib in ("SRC_lib", "SRC_Globals"): os.symlink(f"{ref}/{lib}", f"{top}/{lib}")
    p = f"{d}/lapw0.F"
    if os.path.islink(p): raise SystemExit("lapw0.F is a link")
    src = open(p).read().split("\n")
    if not any("write(777" in l for l in src):
        i = next(k for k, l in enumerate(src) if "endif !EECE the original part remained" in l)
        if not src[i + 2].strip().startswith("50"): raise SystemExit("lapw0.F: end of the atom loop not found")
        src[i + 3:i + 3] = AFTER_LOOP.split("\n"); src[i:i] = IN_LOOP.split("\n")
        os.chmod(p, 0o644); open(p, "w").write("\n".join(src))
        for f in ("lapw0.o", "lapw0"):
            if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
    # Exchange and correlation between the spheres (compare_mesh.py): the star coefficients after xcpot3.
    src = open(f"{d}/lapw0.F").read().split("\n")
    if not any("write(779" in l for l in src):
        i = next(k for k, l in enumerate(src) if "UST,FFT,POTK,imfield,bextene,switch3,delcc)" in l)
        src[i + 1:i + 1] = MESH_DUMP.split("\n")
        open(f"{d}/lapw0.F", "w").write("\n".join(src))
        for f in ("lapw0.o", "lapw0"):
            if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
    # The energy integrals (compare_energy.py), after the call of ENERGY. Without the option KXC and without a
    # charged cell, the original leaves ekinint, excint, ekin and exc2 undefined.
    if not any("write(780" in l for l in src):
        i = next(k for k, l in enumerate(src) if "ekvol1,ekinint,excint,etotal,ekin,exc2,etot_bg,switch3,iprint,delcc)" in l)
        src[i + 1:i + 1] = ENERGY_DUMP.split("\n")
        open(f"{d}/lapw0.F", "w").write("\n".join(src))
        for f in ("lapw0.o", "lapw0"):
            if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
    # Exchange and correlation in the spheres (compare_xc.py): a dump at the end of xcpot1.f, and its sums and
    # those of srolyl.f in the order written (no "omp simd", see above).
    p = f"{d}/xcpot1.f"
    if os.path.islink(p): raise SystemExit("xcpot1.f is a link")
    src = open(p).read().split("\n")
    if not any("write(778" in l for l in src):
        i = max(k for k, l in enumerate(src) if l.strip().upper() == "RETURN")
        src[i:i] = XC_DUMP.split("\n")
        os.chmod(p, 0o644); open(p, "w").write("\n".join(src))
    for name in ("xcpot1.f", "srolyl.f"):
        p = f"{d}/{name}"
        if os.path.islink(p): raise SystemExit(f"{name} is a link")
        src = open(p).read().split("\n")
        kept = [l for l in src if not l.strip().lower().startswith("!$omp simd")]
        if len(kept) != len(src):
            os.chmod(p, 0o644); open(p, "w").write("\n".join(kept))
    plain = "-ffree-form -O2 -fno-tree-vectorize -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch"
    flags = f"{plain} -fopenmp -DFFTW3 -I/usr/include"
    if not os.path.exists(f"{d}/charge.sequential"):
        # charge.f sums with "!$omp simd reduction": with OpenMP gfortran adds in two interleaved lanes (other
        # compilers in four or eight). Without OpenMP the directive is a comment and the sum is the one written.
        r = subprocess.run(["gfortran", *plain.split(), "-c", "charge.f", "-o", "charge.o"], cwd=d, capture_output=True, text=True)
        if r.returncode: raise SystemExit(r.stderr[-2000:])
        open(f"{d}/charge.sequential", "w").write("charge.o was compiled without -fopenmp\n")
        if os.path.exists(f"{d}/lapw0"): os.remove(f"{d}/lapw0")
    r = subprocess.run(["make", "-C", d, "seq", "FC=gfortran", "CC=gcc", "FGEN=", "OMP_SWITCH=-fopenmp", f"FOPT={flags}", "LDFLAGS=-fopenmp",
                        "LIBS=-lopenblas", "R_LIBS=-lfftw3 -lopenblas", "LIBXCROOT=", "ELPAROOT=", "SCALAPACKROOT=", "FFTWROOT=/usr/",
                        "FFTW_LIB=lib/x86_64-linux-gnu", "FFTW_FOPT=-DFFTW3", "FFTW_LIBS=-lfftw3"], capture_output=True, text=True)
    if r.returncode: raise SystemExit(r.stdout[-2000:] + r.stderr[-2000:])
    return f"{d}/lapw0"

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)       # WORKDIR/job/in; prepare() only looks at the options it knows
    d = f"{work}/{job}/in"
    if problem: return job, [problem]
    code, out = ds.run([new, "dstart", "a"], d)
    if code: return job, ["dstart: " + out.strip()[-200:]]
    in0 = open(f"{d}/a.in0_std").read().splitlines()      # as init_lapw does: the FFT mesh that dstart proposes
    if len(in0) < 3: return job, ["in0_std has no line with the FFT mesh"]
    in0[0] = ("TOT " if "tot" in options else "COUL") + in0[0][4:]
    in0[1] = "R2V " + in0[1][4:]                          # writes case.vcoul
    ncon = next((o[4:] for o in options if o.startswith("ncon")), None)
    if ncon: in0[2] = in0[2].split("#")[0].split("NCON")[0].rstrip() + f" NCON {ncon}  # changed"
    ds.put(d, "a.in0", "\n".join(in0) + "\n")
    charge = next((o[6:] for o in options if o.startswith("charge")), "0.0")
    ds.put(d, "a.inm", f"MSR1  {charge}   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n")
    ds.put(d, "lapw0.def", "".join(f"{u:2d},'a.{e}','unknown','formatted',0\n" for u, e in UNITS))
    c1, o1 = ds.run([f"{work}/dump_lapw0/SRC_lapw0/lapw0", "lapw0.def"], d)
    if os.path.exists(f"{d}/a.vcoul"): os.rename(f"{d}/a.vcoul", f"{d}/original.vcoul")
    c2, o2 = ds.run([dump, "a"], d)
    c3, o3 = ds.run([new, "coulomb", "a"], d)
    if not os.path.exists(f"{d}/fort.777") or ("COUL OK" not in o1 and "LAPW0 END" not in o1):
        return job, [f"original: {o1.strip()[-150:]!r}; new returns {c2}: {o2.strip()[-150:]}"]
    if c2: return job, [f"new: {o2.strip()[-200:]}"]
    a, b = tokens(f"{d}/fort.777"), []
    for t in o2.split():
        try: b.append(float(t))
        except ValueError: b.append(t)
    if len(a) != len(b): return job, [f"dump has {len(a)} tokens, ours {len(b)}"]
    bad = sum(x != y or (isinstance(x, float) and math.copysign(1, x) != math.copysign(1, y)) for x, y in zip(a, b))
    if bad:
        open(f"{work}/{job}/ours.dump", "w").write(o2)
        return job, [f"{bad} of {len(a)} numbers differ"]
    if c3: return job, [f"wienx coulomb: {o3.strip()[-200:]}"]
    if open(f"{d}/a.vcoul").read() != open(f"{d}/original.vcoul").read(): return job, ["vcoul differs"]
    shutil.rmtree(f"{work}/{job}")
    return job, (len(a), [])

def main():
    build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    families = {}
    for s in low: families.setdefault(s.split("_")[0], []).append(s)
    jobs = ["si+tot", "gaas+tot", "si", "gaas", *ds.CRYSTALS, "nacl+long", "cscl+long", "fe_bcc+long", "nacl+tot", "mg_hcp+tot", "tric+tot",
            "si+ncon5", "rutile+ncon12", "bi_a7+ncon3", "zno_wz+ncon19", "nacl+charge-1.0", "rutile+charge0.5", "tric+charge1.0", "fe_bcc+charge-0.3+ncon7"]
    jobs += [s for members in families.values() for s in members[:3]] + groups[::9]
    jobs = [j for j in jobs if only in j]
    good = 0; numbers = 0; failures = {}
    with ThreadPoolExecutor(6) as pool:
        for job, result in pool.map(case, enumerate(jobs)):
            if isinstance(result, tuple): good += 1; numbers += result[0]
            else: failures.setdefault("; ".join(result), []).append(job)
    print(f"coulomb: {good} of {len(jobs)} cases identical ({numbers} numbers and labels compared, and vcoul files)")
    for what, who in failures.items(): print(f"  {len(who):4d}  {what[:400]}\n        {' '.join(who)[:600]}")
    sys.exit(good != len(jobs))

if __name__ == "__main__": main()
