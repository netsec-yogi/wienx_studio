#!/usr/bin/env python3
"""Compare lattice, rotations and the basis functions of lapw1 with the original: compare_coors.py WORKDIR [NAME-FILTER]

Cases, potentials and variants of case.in1 as in compare_atpar.py; +rk changes R-MT*K-MAX. Each case has six
k-points: the origin, points on the zone boundary and general points, so that lists with many equal lengths and
lists without any occur, and the number of plane waves changes from one k-point to the next.

The instrumented original (compare_atpar.py) is given more write statements in coors.f: at the first k-point the
reciprocal vectors BR2, PIA, the inverse cell volume, ROTIJ and TAUIJ of every atom and the local rotation
matrices; at every k-point the number of plane waves, RKMT, and for every basis function the integer indices and
the Cartesian vector of K (plane waves in the order of the list, then those chosen for the local orbitals by
LOPW), and the lengths. With the environment variable WIENX_STOP set to "coors" it skips the matrices. Every
number must be identical (zeros regardless of sign). Structures whose spheres overlap must be refused by both.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_atpar as ap

work, here, new = ds.work, ds.here, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_coors"
only = sys.argv[2] if len(sys.argv) > 2 else ""

DUMP = """      call get_environment_variable('WIENX_STOP',wstop)
      if (wstop(1:5) .eq. 'coors') then
        IF (NLO .GT. 0) CALL LOPW(NAT)
        inquire(unit=782,opened=wopen)
        if (.not. wopen) then
          write(782,'(a,l2)') 'LATTICE',ORTHO
          write(782,'(3ES26.17E3)') ((BR2(I,J),J=1,3),I=1,3)
          write(782,'(4ES26.17E3)') PIA,VI
          M = 0
          DO IA = 1, NAT
            DO IV = 1, MULT(IA)
              M = M + 1
              write(782,'(a)') 'ROTIJ'
              write(782,'(3ES26.17E3)') ((ROTIJ(I,J,M),J=1,3),I=1,3)
              write(782,'(3ES26.17E3)') (TAUIJ(I,M),I=1,3)
            ENDDO
          ENDDO
          DO IA = 1, NAT
            write(782,'(a)') 'ROTLOC'
            write(782,'(3ES26.17E3)') ((ROTLOC(I,J,IA),J=1,3),I=1,3)
          ENDDO
        endif
        write(782,'(a,2i8,ES26.17E3)') 'K',NV,NLO,RKMT
        DO I = 1, NV + NLO
          write(782,'(3i6,3ES26.17E3)') KZZ(1,I),KZZ(2,I),KZZ(3,I),XK(I),YK(I),ZK(I)
        ENDDO
        write(782,'(ES26.17E3)') (RK(I),I=1,NV)
        deallocate( RK, XK, YK, ZK, KZZ )
        return
      endif"""

def insert_after(src, marker, lines, what):
    i = next((k for k, l in enumerate(src) if marker in l), None)
    if i is None: raise SystemExit(f"{what}: '{marker}' not found")
    src[i + 1:i + 1] = lines

def build():
    exe = ap.build()
    d = os.path.dirname(exe)
    p = f"{d}/coors.f"; src = open(p).read().split("\n")
    if os.path.islink(p): raise SystemExit("coors.f is a link")
    changed = False
    if not any("write(782" in l for l in src):
        insert_after(src, "CHARACTER*67       ERRMSG", ["      character*80 wstop", "      logical wopen"], "coors.f")
        insert_after(src, "use comr, only : EU", ["      use rotmat, only : ROTIJ, ROTLOC, TAUIJ"], "coors.f")
        i = next(k for k, l in enumerate(src) if "call INIT_MATRICES(NV + NLO, NUMEmin,nmatmax1)" in l)
        src[i:i] = DUMP.split("\n")
        os.chmod(p, 0o644); open(p, "w").write("\n".join(src)); changed = True
    p = f"{d}/calkpt.F"; src = open(p).read().split("\n")
    if not any("wstop" in l for l in src):
        insert_after(src, "DOUBLE PRECISION   TSEC1, TSEC2", ["      character*80 wstop"], "calkpt.F")
        insert_after(src, "if(nmat_only) return", ["      call get_environment_variable('WIENX_STOP',wstop)", "      if (wstop(1:5) .eq. 'coors') return"], "calkpt.F")
        os.chmod(p, 0o644); open(p, "w").write("\n".join(src)); changed = True
    p = f"{d}/lapw1.F"; src = open(p).read().split("\n")
    if not any("wstop" in l for l in src):
        insert_after(src, "CHARACTER*80       DEFFN, ERRFN", ["      character*80 wstop"], "lapw1.F")
        insert_after(src, "CALL CALKPT(nmat_only)", ["         call get_environment_variable('WIENX_STOP',wstop)", "         if (wstop(1:5) .eq. 'coors') goto 10"], "lapw1.F")
        i = next(k for k, l in enumerate(src) if "CALL PRTRES(NUMWK,INFO)" in l)
        src[i:i] = ["      call get_environment_variable('WIENX_STOP',wstop)", "      if (wstop(1:5) .eq. 'coors') stop 'COORS DUMPED'"]
        os.chmod(p, 0o644); open(p, "w").write("\n".join(src)); changed = True
    if changed:
        for f in ("lapw1", "lapw1c"):
            if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
        for target in ("real", "complex"): os.remove(f"{d}/charge.sequential.{target}")
        ap.build()
    return exe

KPOINTS = [("GAMMA", 0, 0, 0, 1), ("GENERAL", 1, 2, 3, 7), ("HALF", 1, 1, 1, 2), ("FACE", 1, 0, 0, 2), ("OTHER", 3, 1, -2, 5), ("NEAR", 1, 0, 0, 100)]

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem
    ap.variant(d, options)
    for o in options:
        if o.startswith("rk"):
            in1 = open(f"{d}/a.in1").read().splitlines(); in1[1] = f"{float(o[2:]):6.2f}" + in1[1][6:]
            ds.put(d, "a.in1", "\n".join(in1) + "\n")
    problem = ap.potential(d)
    if problem: return job, problem
    ds.put(d, "a.klist", "".join(f"{name:<10}{a:10d}{b:10d}{c:10d}{div:10d}{1.0:5.1f}\n" for name, a, b, c, div in KPOINTS) + "END\n")
    ds.put(d, "lapw1.def", "".join(f"{u:2d},'a.{e}','{s}','{f}',{r}\n" for u, e, s, f, r in ap.UNITS))
    env = dict(ds.env, WIENX_STOP="coors")
    r1 = subprocess.run([f"{work}/dump_lapw1/SRC_lapw1/lapw1", "lapw1.def"], cwd=d, env=env, capture_output=True, text=True)
    r2 = subprocess.run([dump, "a"], cwd=d, env=ds.env, capture_output=True, text=True)
    done = "COORS DUMPED" in r1.stdout + r1.stderr
    if not done and r2.returncode:
        overlap = "NN - Error" in r1.stdout + r1.stderr and "overlapping spheres" in r2.stderr
        return job, None, ("overlapping spheres, refused by both" if overlap else "refused by both: " + r2.stderr.strip()[-120:])
    if not done: return job, f"original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode: return job, f"new: {r2.stderr.strip()[-250:]}"
    a = ap.ds_tokens(open(f"{d}/fort.782").read()); b = ap.ds_tokens(r2.stdout)
    if len(a) != len(b):
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        return job, f"dump has {len(a)} tokens, ours {len(b)}"
    bad = [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
    if bad:
        open(f"{work}/{job}/ours.dump", "w").write(r2.stdout)
        worst = max((abs(x - y) / max(abs(x), abs(y)) for _, x, y in bad if isinstance(x, float) and isinstance(y, float)), default=-1)
        return job, f"{len(bad)} of {len(a)} items differ, largest relative difference {worst:.1e}, first {bad[0]}"
    shutil.rmtree(f"{work}/{job}")
    return job, None, len(a)

def main():
    build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    crystals = list(ds.CRYSTALS)
    jobs = ["si", "gaas", *crystals, *[c + "+lo" for c in crystals], *[c + "+lo+rk5.5" for c in crystals[::2]], *[c + "+rk8.5" for c in crystals[1::4]],
            *[c + "+hdlo+lo" for c in crystals[1::3]], *low[::2], *[s + "+lo" for s in low[1::4]], *groups[::6], *[g + "+lo" for g in groups[3::12]]]
    jobs = [j for j in jobs if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(jobs)):
            if result[1]: failures.append(result[:2])
            elif isinstance(result[2], str): refused.append((result[0], result[2]))
            else: good.append(result[2])
    print(f"basis of lapw1: {len(good)} of {len(jobs) - len(refused)} cases identical to the original ({sum(good)} numbers and labels)")
    for job, why in refused: print(f"  {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
