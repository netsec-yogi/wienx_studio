#!/usr/bin/env python3
"""Compare the atomic part of lapw1 (ATPAR) with the original: compare_atpar.py WORKDIR [NAME-FILTER]

Cases are those of compare_dstart.py. The potential is the one `wienx dstart` and `wienx lapw0` produce
(validated separately); case.in1 is the one lstart writes, with variants:
  +lo     a semicore-like local orbital with an energy search for every atom and l = 0, 1
  +lapw   LAPW instead of APW+lo for all l
  +hdlo   a second-derivative local orbital for l = 2
  +ef     another Fermi energy in the first line (the default energies follow it)
  +lns    LNSMAX 2 instead of the value lstart writes
  +nrel   non-relativistic

The original is copied to WORKDIR/dump_lapw1 and given write statements at the end of atpar.F that print, with 17
digits, the linearization energies, the values of the radial functions at the sphere boundary, the local-orbital
parameters and coefficients, the Gaunt coefficients and the radial integrals of the non-spherical potential; it
stops there if the environment variable WIENX_STOP is "atpar". It is built as the lapw0 reference: main sources
with -fno-tree-vectorize (DECISIONS.md D-015), charge.f without OpenMP (D-017), one thread. Every number must be
identical (zeros may differ in sign), and so must the lines the original prints to case.output1 and case.scf1 in
this part. Cases that both programs refuse with an error, and synthetic structures whose spheres overlap (the
original stops in NN before ATPAR), are listed and not counted.
"""
import math, os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds

work, here, ref, new = ds.work, ds.here, ds.ref, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_atpar"
ds.env["OMP_NUM_THREADS"] = "1"
only = sys.argv[2] if len(sys.argv) > 2 else ""

DUMP = """      DO JATOM = 1, NAT
        write(781,'(a,3i6)') 'ATOM',JATOM,NT,nloat
        write(781,'(ES26.17E3)') (E(J,JATOM),J=1,LMAX)
        write(781,'(a,20l2)') 'LAPW',(lapw(L,JATOM),L=0,LMAX-1)
        DO J = 1, NT
          write(781,'(a,i4,5ES26.17E3)') 'U',J-1,P(J,JATOM),DP(J,JATOM),PE(J,JATOM),DPE(J,JATOM),PEI(J,JATOM)
        ENDDO
        DO L = 0, LOMAX
          write(781,'(a,2i4)') 'ILO',L,ilo(L,JATOM)
          write(781,'(ES26.17E3)') (ELO(L,jlo,JATOM),jlo=1,nloat)
          DO jlo = 1, ilo(L,JATOM)
            write(781,'(a,2i4,7ES26.17E3)') 'LO',L,jlo,PLO(L,jlo,JATOM),DPLO(L,jlo,JATOM),PI12LO(L,jlo,JATOM), &
               PE12LO(L,jlo,JATOM),ALO(L,jlo,JATOM),BLO(L,jlo,JATOM),CLO(L,jlo,JATOM)
            write(781,'(ES26.17E3)') (PILOLO(L,jlo,klo,JATOM),klo=1,ilo(L,JATOM))
          ENDDO
        ENDDO
        IF (INS .EQ. 0) THEN
          write(781,'(a,2i8)') 'NS',LMMAX(JATOM),LQIND(JATOM)
          DO LQX = 1, LQIND(JATOM)
            L0 = LQNS(1,LQX,JATOM) - 1
            LP = LQNS(3,LQX,JATOM) - 1
            LM1 = LQNS(4,LQX,JATOM)
            write(781,'(a,6i4,5ES26.17E3)') 'T',(LQNS(I,LQX,JATOM),I=1,6),GFAC(LQX,JATOM), &
               VNS1(L0+1,LM1,LP+1,JATOM),VNS2(L0+1,LM1,LP+1,JATOM),VNS3(L0+1,LM1,LP+1,JATOM)
            IF (L0 .LE. LOMAX) THEN
              DO jlo = 1, ilo(L0,JATOM)
                write(781,'(a,2ES26.17E3)') 'TL',VNS1LO(L0+1,LM1,LP+1,jlo,JATOM),VNS2LO(L0+1,LM1,LP+1,jlo,JATOM)
                IF (LP .LE. LOMAX) THEN
                  DO klo = 1, ilo(LP,JATOM)
                    write(781,'(ES26.17E3)') VNS3LO(L0+1,LM1,LP+1,jlo,klo,JATOM)
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDDO
      close(781)
      call get_environment_variable('WIENX_STOP',fname)
      if (fname(1:5) .eq. 'atpar') then
        call flush(6)
        call flush(21)
        stop 'ATPAR DUMPED'
      endif"""
UNITS = [(4, "klist", "unknown", "formatted", -1), (5, "in1", "old", "formatted", -1), (6, "output1", "unknown", "formatted", 0),
         (10, "vector", "unknown", "unformatted", 9000), (11, "energy", "unknown", "formatted", 0), (15, "vtau", "unknown", "formatted", -1),
         (17, "vspmgga", "unknown", "formatted", -1), (18, "vsp", "old", "formatted", -1), (19, "vns", "unknown", "formatted", -1),
         (20, "struct", "old", "formatted", -1), (21, "scf1", "unknown", "formatted", 0), (55, "vec", "unknown", "formatted", 0),
         (71, "nsh", "unknown", "unformatted", 0)]

def build():
    """The instrumented original, real and complex version: WORKDIR/dump_lapw1/SRC_lapw1/lapw1 and lapw1c."""
    top = f"{work}/dump_lapw1"; d = f"{top}/SRC_lapw1"
    if not os.path.isdir(d):
        os.makedirs(top, exist_ok=True)
        shutil.copytree(f"{ref}/SRC_lapw1", d, symlinks=True)
        for lib in ("SRC_lib", "SRC_Globals"): os.symlink(f"{ref}/{lib}", f"{top}/{lib}")
        subprocess.run(["make", "-C", d, "clean"], capture_output=True)
    p = f"{d}/atpar.F"
    if os.path.islink(p): raise SystemExit("atpar.F is a link")
    src = open(p).read().split("\n")
    if not any("write(781" in l for l in src):
        i = next(k for k, l in enumerate(src) if l.strip() == "CALL END_RADIAL")
        src[i:i] = DUMP.split("\n")
        os.chmod(p, 0o644); open(p, "w").write("\n".join(src))
    plain = "-ffree-form -O2 -fno-tree-vectorize -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch"
    flags = f"{plain} -fopenmp"
    for target in ("real", "complex"):
        r = subprocess.run(["make", "-C", d, target, "FC=gfortran", "CC=gcc", "FGEN=", "OMP_SWITCH=-fopenmp", f"FOPT={flags}", "LDFLAGS=-fopenmp",
                            "R_LIBS=-lopenblas", "LIBXCROOT=", "ELPAROOT=", "SCALAPACKROOT="], capture_output=True, text=True)
        if r.returncode: raise SystemExit(r.stdout[-3000:] + r.stderr[-3000:])
        # charge.f without OpenMP (D-017): replace the object and link again
        marker = f"{d}/charge.sequential.{target}"
        if not os.path.exists(marker):
            r = subprocess.run(["gfortran", *plain.split(), "-c", "charge.f", "-o", "charge.o"], cwd=d, capture_output=True, text=True)
            if r.returncode: raise SystemExit(r.stderr[-2000:])
            exe = f"{d}/lapw1" + ("c" if target == "complex" else "")
            os.remove(exe)
            r = subprocess.run(["make", "-C", d, target, "FC=gfortran", "CC=gcc", "FGEN=", "OMP_SWITCH=-fopenmp", f"FOPT={flags}", "LDFLAGS=-fopenmp",
                                "R_LIBS=-lopenblas", "LIBXCROOT=", "ELPAROOT=", "SCALAPACKROOT=", "-o", "charge.o"], capture_output=True, text=True)
            if r.returncode or not os.path.exists(exe): raise SystemExit(r.stdout[-3000:] + r.stderr[-3000:])
            open(marker, "w").write("charge.o was compiled without -fopenmp\n")
    return f"{d}/lapw1"

def potential(d):
    """vsp and vns from the starting density. Returns an error message or None."""
    code, out = ds.run([new, "dstart", "a"], d)
    if code: return "dstart: " + out.strip()[-200:]
    in0 = open(f"{d}/a.in0_std").read().splitlines()
    if len(in0) < 3: return "in0_std has no line with the FFT mesh"
    in0[0] = "TOT  XC_PBE"; in0[1] = "NR2V IFFT      (R2V)"
    ds.put(d, "a.in0", "\n".join(in0) + "\n")
    ds.put(d, "a.inm", "MSR1  0.0   YES  (BROYD/PRATT, BG charge (-1 for core hole), norm)\n0.20            mixing FACTOR\n")
    code, out = ds.run([new, "lapw0", "a"], d)
    if code: return "lapw0: " + out.strip()[-200:]
    return None

def variant(d, options):
    if not os.path.exists(f"{d}/a.in1"): shutil.copy(f"{d}/a.in1c", f"{d}/a.in1")   # the atomic part is the same in lapw1c
    in1 = open(f"{d}/a.in1").read().splitlines()
    if "ef" in options: in1[0] = "WFFIL  EF=  0.6234567   (WFFIL, WFPRI, ENFIL, SUPWF)"
    if "lns" in options:
        t = in1[1].split(); in1[1] = f"{float(t[0]):6.2f}{int(t[1]):7d}   2   (R-MT*K-MAX,MAX L IN WF,V-NMT)"
    out, i = in1[:2], 2
    while not in1[i].startswith("K-VECTORS"):
        t = in1[i].split(); n = int(t[1]); lines = in1[i + 1:i + 1 + n]; i += 1 + n
        if "lapw" in options: lines = [l[:26] + " 0" for l in lines]
        if "lo" in options:
            extra = []
            for l in lines:
                extra.append(l)
                if l[1] in "01" and not any(x[1] == l[1] for x in extra[:-1]):
                    extra.append(f" {l[1]}{-1.5:8.2f}  {0.002:9.4f} CONT 0")
            lines = extra
        if "helo" in options:      # a local orbital at high energy for s and p
            extra = []
            for l in lines:
                extra.append(l)
                if l[1] in "01" and not any(x[1] == l[1] for x in extra[:-1]):
                    extra.append(f" {l[1]}{3.5:8.2f}  {0.0:9.4f} CONT 0")
            lines = extra
        if "hdlo" in options and not any(l[1] == "2" for l in lines):
            lines += [f" 2{0.3:8.2f}  {0.0:9.4f} CONT 1", f" 2{0.3:8.2f}  {0.0:9.4f} CONT 2"]
        out.append(f"{float(t[0]):6.2f}{len(lines):5d}{int(t[2]):3d}      (GLOBAL E-PARAMETER WITH n OTHER CHOICES, global APW/LAPW)")
        out += lines
    ds.put(d, "a.in1", "\n".join(out + in1[i:]) + "\n")
    if "nrel" in options:
        s = open(f"{d}/a.struct").read().replace("RELA", "NREL", 1); ds.put(d, "a.struct", s)

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem
    variant(d, options)
    problem = potential(d)
    if problem: return job, problem
    ds.put(d, "a.klist", f"{'GAMMA':<10}{0:10d}{0:10d}{0:10d}{1:10d}{1.0:5.1f}\nEND\n")
    ds.put(d, "lapw1.def", "".join(f"{u:2d},'a.{e}','{s}','{f}',{r}\n" for u, e, s, f, r in UNITS))
    env = dict(ds.env, WIENX_STOP="atpar")
    r1 = subprocess.run([f"{work}/dump_lapw1/SRC_lapw1/lapw1", "lapw1.def"], cwd=d, env=env, capture_output=True, text=True)
    r2 = subprocess.run([dump, "a"], cwd=d, env=ds.env, capture_output=True, text=True)
    r3 = subprocess.run([dump, "a", "--text"], cwd=d, env=ds.env, capture_output=True, text=True)
    stopped = "ATPAR DUMPED" in r1.stdout + r1.stderr
    if not stopped and r2.returncode: return job, None, "refused by both: " + r2.stderr.strip()[-120:]
    if not stopped and "NN - Error" in r1.stdout + r1.stderr:
        # lapw1 checks for overlapping spheres before ATPAR; that check belongs to the next stage of the migration
        return job, None, "the original stops before ATPAR: overlapping spheres"
    if not stopped: return job, f"original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode or r3.returncode: return job, f"new: {(r2.stderr + r3.stderr).strip()[-250:]}"
    a = ds_tokens(open(f"{d}/fort.781").read()); b = ds_tokens(r2.stdout)
    if len(a) != len(b):
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        return job, f"dump has {len(a)} tokens, ours {len(b)}"
    bad = [(x, y) for x, y in zip(a, b) if x != y]
    if bad:
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        worst = max((abs(x - y) / max(abs(x), abs(y)) for x, y in bad if isinstance(x, float) and isinstance(y, float)), default=-1)
        return job, f"{len(bad)} of {len(a)} items differ, largest relative difference {worst:.1e}, first {bad[0]}"
    # the printed lines: output1 from the first atom to the end of ATPAR, and all of scf1
    text, scf = r3.stdout.split("=== scf1\n")
    out1 = open(f"{d}/a.output1").read()
    start = out1.find("\n   NOT EQUIV ATOM")
    if out1[start:] != text:
        open(f"{work}/{job}/ours.output1", "w").write(text)
        return job, "output1 differs"
    theirs = open(f"{d}/a.scf1").read()
    if not theirs.endswith(scf):
        open(f"{work}/{job}/ours.scf1", "w").write(scf)
        return job, "scf1 differs"
    shutil.rmtree(f"{work}/{job}")
    return job, None, len(a)

def ds_tokens(text):
    out = []
    for t in text.split():
        if t in ("T", "F"): t = "1" if t == "T" else "0"
        try: out.append(float(t))
        except ValueError: out.append(t)
    return out

def main():
    build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    crystals = list(ds.CRYSTALS)
    jobs = ["si", "gaas", *crystals, *[c + "+lo" for c in crystals], *[c + "+helo" for c in crystals], *[c + "+lapw" for c in crystals[::2]], *[c + "+hdlo" for c in crystals[1::2]],
            *[c + "+ef+lns" for c in crystals[::3]], *[c + "+nrel+lo" for c in crystals[1::3]], "si+lo+hdlo+ef", "gaas+lapw+lo",
            *low[::3], *[s + "+lo" for s in low[1::6]], *groups[::8], *[g + "+lo+ef" for g in groups[4::16]]]
    jobs = [j for j in jobs if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(jobs)):
            if result[1]: failures.append(result[:2])
            elif isinstance(result[2], str): refused.append((result[0], result[2]))
            else: good.append(result[2])
    print(f"atomic part of lapw1: {len(good)} of {len(jobs) - len(refused)} cases identical to the original ({sum(good)} numbers and labels, printed lines)")
    for job, why in refused: print(f"  {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
