#!/usr/bin/env python3
"""Compare `wienx lapw2 -so` with `x lapw2 -c -so` of the original: compare_lapw2so.py WORKDIR [CASE ...]

The cases of compare_lapwso.py. The original prepares each one (`init_lapw -b`, `x lapw0`, `x lapw1`, `x lapwso`
with the template of case.inso); both programs then read the same eigenvalues and eigenvectors of lapwso. Without
spin polarization `lapw2 -so`, with it `lapw2 -so -up` and `-dn`; each with the tetrahedron method, with `TEMP` and
with `TEMPS` (0.004 Ry), and once as `-fermi`.

Runs that the original refuses (too few states for the electrons) must be refused by WienX too.

Required:
  case.scf2, case.weight   byte for byte (Fermi energy, bands, charges, sum of eigenvalues; weights)
  case.clmval              as compare_alm.py requires it: sphere part the same text with numbers within 1e-11 of the
                           largest value of their function, the same stars with coefficients within 1e-11 of the
                           largest one
JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import os, shutil, sys
from concurrent.futures import ThreadPoolExecutor
import compare_lapwso as so
import compare_alm as am

work, new, sh, ds = so.work, so.new, so.sh, so.ds
METHODS = (("tetra", None), ("temp", "TEMP     0.004"), ("temps", "TEMPS    0.004"))

def case(name):
    polarized = name in so.POLARIZED
    crystal = so.CRYSTALS[so.POLARIZED.get(name, name)]
    c = "c"; top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True); os.makedirs(d)
    open(f"{d}/c.struct", "w").write(ds.struct(name, *crystal))
    sp = "-sp" if polarized else ""
    code, out = sh(f"init_lapw -b {sp} -numk 60 -rkmax 5.5 > init.log 2>&1 && x lapw0 > lapw0.log 2>&1", d)
    if code or not os.path.exists(f"{d}/c.vsp{'up' if polarized else ''}"): return name, ["the original could not prepare the case"], {}
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    spins = ["up", "dn"] if polarized else [""]
    for s in spins:
        code, out = sh(f"x lapw1 {complex_} {'-' + s if s else ''}", d)
        if code or "LAPW1 END" not in out: return name, [f"lapw1 of the original: {out.strip()[-150:]}"], {}
    open(f"{d}/{c}.inso", "w").write(so.inso())
    code, out = sh(f"x lapwso {complex_} {'-up' if polarized else ''}", d)
    if code or "LAPWSO END" not in out: return name, [f"lapwso of the original: {out.strip()[-150:]}"], {}
    if not complex_: shutil.copy(f"{d}/{c}.in2", f"{d}/{c}.in2c")
    in2 = open(f"{d}/{c}.in2c").read().splitlines()
    bad, seen = [], {"runs": 0, "same": 0, "stars": 0.0, "complex": bool(complex_), "metal": False}
    for label, line in METHODS:
        lines = list(in2)
        if line: lines[2] = line
        open(f"{d}/{c}.in2c", "w").write("\n".join(lines) + "\n")
        for s in spins:
            flag = f"-{s}" if s else ""
            files = [f"scf2{s}", f"weight{s}", f"clmval{s}"]
            for fermi in ("", "-fermi") if label == "tetra" else ("",):
                seen["runs"] += 1
                tag = f"{label} {flag} {fermi}".strip()
                for f in files:
                    if os.path.exists(f"{d}/{c}.{f}"): os.remove(f"{d}/{c}.{f}")
                code, out = sh(f"x lapw2 -c -so {flag} {fermi}", d)
                # -fermi leaves the input as FERMI until the next call restores it
                if os.path.exists(f"{d}/.oldin2"): shutil.move(f"{d}/.oldin2", f"{d}/{c}.in2c")
                if code or ("LAPW2 END" not in out and "weights written" not in out):
                    # not enough states for the electrons, for instance: both must refuse
                    code, mine = sh(f"{new} lapw2 {c} -so {flag} {fermi}", d)
                    if code: seen["refused"] = seen.get("refused", 0) + 1; seen["runs"] -= 1
                    else: bad.append(f"{tag}: lapw2 of the original: {out.strip()[-150:]}")
                    continue
                compared = files[:2] if fermi else files
                for f in compared: shutil.move(f"{d}/{c}.{f}", f"{d}/ref.{f}")
                code, out = sh(f"{new} lapw2 {c} -so {flag} {fermi}", d)
                if code and "QTL-B" not in out: bad.append(f"{tag}: wienx lapw2: {out.strip()[-300:]}"); continue
                before = len(bad)
                for f in compared[:2]:
                    if open(f"{d}/{c}.{f}").read() != open(f"{d}/ref.{f}").read(): bad.append(f"{tag}: case.{f} is not the file of the original")
                if not fermi:
                    theirs, ours = open(f"{d}/ref.clmval{s}").read(), open(f"{d}/{c}.clmval{s}").read()
                    mark = "    VALENCE CHARGE DENSITY IN INTERSTITIAL"
                    problem = am.clm_text(theirs[:theirs.find(mark)], ours[:ours.find(mark)])
                    if problem: bad.append(f"{tag}: case.clmval{s}: {problem}")
                    else:
                        problem, stars, w = am.plane_waves(theirs[theirs.find(mark):], ours[ours.find(mark):])
                        if problem: bad.append(f"{tag}: case.clmval{s}, interstitial: {problem}")
                        else: seen["stars"] = max(seen["stars"], w)
                    seen["metal"] = seen["metal"] or "(metal)" in open(f"{d}/ref.scf2{s}").read()
                if len(bad) == before: seen["same"] += 1
                else:
                    m = f"{d}/differs_{tag.replace(' ', '_')}"; os.makedirs(m, exist_ok=True)
                    for f in compared:
                        shutil.copy(f"{d}/{c}.{f}", f"{m}/{c}.{f}"); shutil.copy(f"{d}/ref.{f}", f"{m}/ref.{f}")
    if not bad: shutil.rmtree(top)
    return name, bad, seen

def main():
    names = sys.argv[2:] or list(so.CRYSTALS) + list(so.POLARIZED)
    runs = same = failed = complex_ = metals = refused = 0; worst = 0.0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, seen in pool.map(case, names):
            runs += seen.get("runs", 0); refused += seen.get("refused", 0); same += seen.get("same", 0); complex_ += seen.get("complex", False); metals += seen.get("metal", False)
            worst = max(worst, seen.get("stars", 0.0))
            print(f"{name:<14} {'ok' if not bad else 'DIFFERENT'}  {seen.get('same', 0)}/{seen.get('runs', 0)} runs, plane waves {seen.get('stars', 0.0):.1e}"
                  + (" (complex)" if seen.get("complex") else ""), flush=True)
            for b in bad: print("    " + b)
            failed += bool(bad)
    print(f"\n{len(names)} cases ({complex_} without inversion, {metals} metals), {failed} with differences; {same} of {runs} runs of wienx lapw2 -so "
          f"on the files of the original's lapwso agree with the original: case.scf2 and case.weight byte for byte, the density in the spheres "
          f"within 1e-11 of the largest value of each function, the plane waves to {worst:.1e} of the largest coefficient; {refused} runs refused by both programs")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
