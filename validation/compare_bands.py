#!/usr/bin/env python3
"""Compare the band structure along a path of k-points with WIEN2k 24.1: `x lapw1 -band` and `x spaghetti`
against `wienx lapw1 -band` and `wienx spaghetti`.

usage: compare_bands.py WORKDIR [CASEDIR ...]

Cases: the crystals of compare_dstart.py (one of them simplified; lattices H, B, F, P, R, CXY, CYZ, CXZ with an oblique angle and a
triclinic cell), each initialised by init_lapw of WIEN2k and given the potential of its starting density by
`x lapw0`; and every CASEDIR, the directory of a calculation of WIEN2k that holds a potential (with
case.vspup both spins are done, with case.in1c the complex programs are used).

Paths: the template of WIEN2k for the lattice where there is one (fcc, bcc, hcp, simple cubic), else the
usual path of `wienx kpath` if it knows one (simple tetragonal and orthorhombic lattices, the latter with three
jumps), and for every case a path of four lines with a jump between two of them, which the original draws as
a break.
case.insp: the template of WIEN2k with the Fermi energy of the case (eV relative to it), and one in Ry with a
range of bands, another length of a break and no title.

Two comparisons for every path, spin and case.insp:
  exact   `wienx spaghetti` reads case.output1 of the original's lapw1: case.spaghetti_ene and case.bands.agr
          must be those of the original byte for byte;
  whole   the same two files from `wienx lapw1 -band` and `wienx spaghetti`: the eigenvalues of the two lapw1
          differ in their last digits (DECISIONS D-017), so the files are compared as numbers; the largest
          difference of an energy is printed, and how many of the files are identical nevertheless.

For every CASEDIR also `wienx bands` (which writes the path of the lattice and case.insp itself): the original
then runs on these two files and must leave the same two files of bands, byte for byte, and the files of lapw1
for the k-mesh must be as they were.

JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds

work, here = ds.work, ds.here
root = f"{here}/../.reference/wienroot"; new = ds.new; templates = f"{here}/../.reference/SRC_templates"
env = dict(os.environ, WIENROOT=root, PATH=f"{root}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat",
           OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", OMP_STACKSIZE="256M")

# the CYZ crystal of compare_dstart.py has spheres that overlap, which init_lapw refuses: one atom instead
CRYSTALS = dict(ds.CRYSTALS, se_cyz=("CYZ", (8.2, 7.4, 9.1, 90, 90, 90), [("Se", 34, 2.1, 5e-5, [(0, 0, 0)])]),
                al_ortho=("P", (5.9, 6.6, 7.4, 90, 90, 90), [("Al", 13, 2.3, 1e-4, [(0, 0, 0)])]))

def sh(command, d, timeout=3600):
    r = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + command], cwd=d, env=env, capture_output=True, text=True, timeout=timeout)
    return r.returncode, r.stdout + r.stderr

def generic():
    """Four lines; between the second and the third the path jumps (the original draws a break there)."""
    lines_ = [[("GAMMA", (0, 0, 0)), ("A1", (8, 0, 0)), ("A2", (8, 8, 0))], [("B1", (0, 0, 8)), ("GAMMA", (0, 0, 0)), ("C1", (8, 8, 8))]]
    points = []
    for corners in lines_:
        points.append(corners[0])
        for (_, a), (name, b) in zip(corners, corners[1:]):
            points += [(name if i == 8 else "", tuple(a[j] + (b[j] - a[j]) * i // 8 for j in range(3))) for i in range(1, 9)]
    rows = [f"{name:<10}{k[0]:5d}{k[1]:5d}{k[2]:5d}{16:5d}{2.0:5.1f}" for name, k in points]
    rows[0] += "-8.00 8.00"
    return "\n".join(rows) + "\nEND\n"

def insp(fermi, variant):
    t = open(f"{templates}/case.insp").read().replace("x.xxxx", f"{fermi:.5f}")
    if variant:
        t = t.replace("10.0  15.0   3.0 ", "10.0  15.0   1.5 ").replace(" 1.0   1    1 ", " 1.0   1    0 ")
        t = t.replace("-14.0  8.0  2 ", " -1.0  2.0  1 ").replace("1   999 ", "2     5 ")
    return t

def numbers(text):
    return [[float(x) for x in l.split()] for l in text.splitlines() if re.fullmatch(r"[-\d.\s]+", l) and l.strip()]

def case(job):
    name, source = job
    # the programs of WIEN2k take the name of the case from the name of the directory
    c = "c" if source is None else os.path.basename(source.rstrip("/"))
    top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True)
    if source is None:
        os.makedirs(d)
        open(f"{d}/c.struct", "w").write(ds.struct(name, *CRYSTALS[name]))
        code, out = sh("init_lapw -b -numk 100 -rkmax 6 > init.log 2>&1 && x lapw0 > lapw0.log 2>&1", d)
        if code or not os.path.exists(f"{d}/c.vsp"): return name, ["the original could not prepare the case"], {}
    else:
        keep = lambda _, names: [n for n in names if "broyd" in n or "vector" in n or n.endswith(".old")]
        shutil.copytree(source, d, ignore=keep)
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    spins = ["up", "dn"] if os.path.exists(f"{d}/{c}.vspup") and os.path.getsize(f"{d}/{c}.vspup") else [""]
    fermi = 0.5
    if os.path.exists(f"{d}/{c}.scf"):
        found = re.findall(r":FER.*=\s*(-?[\d.]+)", open(f"{d}/{c}.scf").read())
        if found: fermi = float(found[-1])
    lattice = open(f"{d}/{c}.struct").read().splitlines()[1][:3].strip()
    cell = [float(x) for x in re.findall(r"[\d.]{10}", open(f"{d}/{c}.struct").read().splitlines()[3])[:6]]
    template = {"F": "fcc", "B": "bcc", "H": "hcp"}.get(lattice)
    if lattice == "P" and len(set(cell[:3])) == 1 and cell[3:] == [90, 90, 90]: template = "simple_cubic"
    paths = [("jump", generic())] + ([(template, open(f"{templates}/{template}.klist").read())] if template else [])
    if not template and sh(f"{new} kpath {c} -points 60", d)[0] == 0:
        paths.append(("usual", open(f"{d}/{c}.klist_band").read()))
    bad, seen = [], {"exact": 0, "whole": 0, "same": 0, "delta": 0.0}
    for label, klist in paths:
        open(f"{d}/{c}.klist_band", "w").write(klist)
        for spin in spins:
            s = f"-{spin}" if spin else ""
            code, out = sh(f"x lapw1 -band {complex_} {s}", d)
            if code or "LAPW1 END" not in out: bad.append(f"{label}{s}: lapw1 of the original: {out.strip()[-120:]}"); continue
            shutil.copy(f"{d}/{c}.output1{spin}", f"{d}/original.output1{spin}")
            code, out = sh(f"{new} lapw1 {c} -band {complex_} {s}", d)
            if code: bad.append(f"{label}{s}: wienx lapw1: {out.strip()[-200:]}"); continue
            shutil.copy(f"{d}/{c}.output1{spin}", f"{d}/wienx.output1{spin}")
            files = [f"{c}.spaghetti{spin}_ene", f"{c}.bands{spin}.agr"]
            for variant in (0, 1):
                open(f"{d}/{c}.insp", "w").write(insp(fermi, variant))
                shutil.copy(f"{d}/original.output1{spin}", f"{d}/{c}.output1{spin}")
                for f in files:
                    if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
                code, out = sh(f"x spaghetti {s}", d)
                if not all(os.path.exists(f"{d}/{f}") and os.path.getsize(f"{d}/{f}") for f in files):
                    bad.append(f"{label}{s} insp {variant}: spaghetti of the original: {out.strip()[-120:]}"); continue
                original = [open(f"{d}/{f}").read() for f in files]
                code, out = sh(f"{new} spaghetti {c} {s}", d)
                if code: bad.append(f"{label}{s} insp {variant}: wienx spaghetti: {out.strip()[-200:]}"); continue
                for f, o in zip(files, original):
                    mine = open(f"{d}/{f}").read()
                    if mine == o: seen["exact"] += 1
                    else:
                        bad.append(f"{label}{s} insp {variant}: {f} differs")
                        open(f"{d}/{label}{spin}_{variant}_{f}.original", "w").write(o); shutil.copy(f"{d}/{f}", f"{d}/{label}{spin}_{variant}_{f}.wienx")
                shutil.copy(f"{d}/wienx.output1{spin}", f"{d}/{c}.output1{spin}")
                code, out = sh(f"{new} spaghetti {c} {s}", d)
                if code: bad.append(f"{label}{s} insp {variant}: wienx spaghetti after wienx lapw1: {out.strip()[-200:]}"); continue
                for f, o in zip(files, original):
                    mine = open(f"{d}/{f}").read()
                    a, b = numbers(o), numbers(mine)
                    if [len(x) for x in a] != [len(x) for x in b] or [l for l in o.splitlines() if "@" in l] != [l for l in mine.splitlines() if "@" in l]:
                        bad.append(f"{label}{s} insp {variant}: {f} after wienx lapw1 has other lines"); continue
                    delta = max((abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q)), default=0.0)
                    seen["whole"] += 1; seen["same"] += mine == o; seen["delta"] = max(seen["delta"], delta)
                    # an energy in eV with four or five decimals: the last digit may be rounded the other way
                    if delta > 2e-4: bad.append(f"{label}{s} insp {variant}: {f} after wienx lapw1 differs by {delta:.2e}")
    if source is not None:
        # the whole in one step: the path and case.insp of `wienx bands`, then the original on the same two files
        mesh = [f"{c}.{e}{spin}" for spin in spins for e in ("energy", "vector", "output1", "scf1")]
        before = {f: open(f"{d}/{f}", "rb").read() for f in mesh if os.path.exists(f"{d}/{f}")}
        for f in (f"{c}.klist_band", f"{c}.insp"): os.remove(f"{d}/{f}")
        code, out = sh(f"{new} bands {c} -points 60", d)
        if code and "no usual path" in out:   # a lattice without a path of its own: corners with a jump
            code, out = sh(f"{new} bands {c} -points 60 -emin -9 -emax 5.5 -corners 'GAMMA 0 0 0, X 1 0 0, M 1 1 0 | Z 0 0 1/2, GAMMA 0 0 0'", d)
        if code: bad.append(f"wienx bands: {out.strip()[-200:]}")
        else:
            seen["step"] = 0
            if any(not os.path.exists(f"{d}/{f}") or open(f"{d}/{f}", "rb").read() != b for f, b in before.items()):
                bad.append("wienx bands: the files of the k-mesh are not as before")
            files = [f"{c}.{e}" for spin in spins for e in (f"spaghetti{spin}_ene", f"bands{spin}.agr")]
            mine = {f: open(f"{d}/{f}").read() for f in files}
            for f in files: os.remove(f"{d}/{f}")
            for spin in spins:
                s = f"-{spin}" if spin else ""
                code, out = sh(f"x lapw1 -band {complex_} {s} && x spaghetti {s}", d)
                if code: bad.append(f"one step{s}: the original: {out.strip()[-120:]}")
            for f in files:
                if os.path.exists(f"{d}/{f}") and open(f"{d}/{f}").read() == mine[f]: seen["step"] += 1
                else: bad.append(f"one step: {f} differs"); open(f"{d}/{f}.wienx", "w").write(mine[f])
    if not bad: shutil.rmtree(top)
    return name, bad, seen

def main():
    jobs = [(n, None) for n in CRYSTALS] + [(os.path.basename(os.path.dirname(os.path.dirname(a.rstrip("/")))) + "_" + os.path.basename(a.rstrip("/")), os.path.abspath(a)) for a in sys.argv[2:]]
    total = {"exact": 0, "whole": 0, "same": 0, "delta": 0.0}; failed = 0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, seen in pool.map(case, jobs):
            for k in ("exact", "whole", "same"): total[k] += seen.get(k, 0)
            total["delta"] = max(total["delta"], seen.get("delta", 0.0))
            total["step"] = total.get("step", 0) + seen.get("step", 0)
            print(f"{name:<24} {'ok' if not bad else 'DIFFERENT'}  exact {seen.get('exact', 0)}, whole {seen.get('same', 0)}/{seen.get('whole', 0)} identical, largest difference {seen.get('delta', 0.0):.1e}"
                  + (f", one step {seen['step']}" if "step" in seen else ""), flush=True)
            for b in bad: print("    " + b)
            failed += bool(bad)
    print(f"\n{len(jobs)} cases, {failed} with differences; {total['exact']} files of wienx spaghetti identical to the original's on the same "
          f"case.output1;\nafter wienx lapw1: {total['same']} of {total['whole']} files identical, largest difference of a number {total['delta']:.1e};\n"
          f"wienx bands (path, case.insp, lapw1, spaghetti): {total.get('step', 0)} files identical to those of the original run on its path and case.insp")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
