#!/usr/bin/env python3
"""Compare the band structure along a path of k-points with WIEN2k 24.1: `x lapw1 -band` and `x spaghetti`
against `wienx lapw1 -band` and `wienx spaghetti`.

usage: compare_bands.py WORKDIR [CASEDIR ...]

Cases: the crystals of compare_dstart.py (one of them simplified; lattices H, B, F, P, R, CXY, CYZ, CXZ with an oblique angle and a
triclinic cell) and one-atom crystals of the lattices whose usual path follows the cell (B and F tetragonal and
orthorhombic, CXZ, a C lattice with two equal axes, R with an angle above 90 degrees, P and CXZ monoclinic),
each initialised by init_lapw of WIEN2k and given the potential of its starting density by
`x lapw0`; and every CASEDIR, the directory of a calculation of WIEN2k that holds a potential (with
case.vspup both spins are done, with case.in1c the complex programs are used).

Paths: the template of WIEN2k for the lattice where there is one (fcc, bcc, hcp, simple cubic), else the
usual path of `wienx kpath` (for every lattice of WIEN2k; most have jumps), and for every case a path of four lines with a jump between two of them, which the original draws as
a break.
case.insp: the template of WIEN2k with the Fermi energy of the case (eV relative to it), and one in Ry with a
range of bands, another length of a break and no title.

Also for every case two k-points and the same two moved by a vector of the reciprocal lattice, written in the
units of case.klist: `wienx lapw1 -band` must give them the same energies (the test of these units); and on
the usual path the corners named N and N1 that are one point of the crystal (the one is the other inverted and
moved by a vector of the reciprocal lattice) must have the same energies, to the 1/1000 of a reciprocal vector
that the corners are rounded to.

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

AL = [("Al", 13, 2.3, 1e-4, [(0, 0, 0)])]
# the CYZ crystal of compare_dstart.py has spheres that overlap, which init_lapw refuses: one atom instead
CRYSTALS = dict(ds.CRYSTALS, se_cyz=("CYZ", (8.2, 7.4, 9.1, 90, 90, 90), [("Se", 34, 2.1, 5e-5, [(0, 0, 0)])]),
                al_ortho=("P", (5.9, 6.6, 7.4, 90, 90, 90), [("Al", 13, 2.3, 1e-4, [(0, 0, 0)])]),
                # the lattices whose usual path follows the cell, one atom each
                al_bct1=("B", (7.2, 7.2, 5.6, 90, 90, 90), AL), in_bct2=("B", (6.15, 6.15, 9.35, 90, 90, 90), [("In", 49, 2.5, 1e-5, [(0, 0, 0)])]),
                al_orci=("B", (5.6, 6.4, 7.6, 90, 90, 90), AL), al_orcf1=("F", (6.0, 9.5, 10.5, 90, 90, 90), AL),
                al_orcf2=("F", (10.2, 7.0, 8.4, 90, 90, 90), AL), al_fct=("F", (8.0, 8.0, 6.0, 90, 90, 90), AL),
                al_cxz=("CXZ", (6.2, 7.0, 8.4, 90, 90, 90), AL), al_cxy_tet=("CXY", (7.6, 7.6, 6.0, 90, 90, 90), AL),
                al_rhl2=("R", (9.0, 9.0, 5.0, 90, 90, 120), AL), al_mcl=("P", (5.6, 6.8, 7.4, 90, 90, 77), AL),
                al_mcl_b=("P", (7.4, 5.2, 6.1, 90, 90, 112), AL), al_mclc=("CXZ", (9.4, 5.6, 6.6, 90, 90, 68), AL))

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

def energies(path):
    """The eigenvalues of every k-point of a case.energy file."""
    lines = open(path).read().splitlines()
    out, i = [], 0
    while i < len(lines):
        m = re.fullmatch(r"(?:\s*-?\d\.\d{12}E[-+]\d\d){3}.{10}\s*(\d+)\s+(\d+)\s+[\d.]+\s*", lines[i])
        if not m: i += 1; continue
        n = int(m.group(2))
        out.append([float(l.split()[1].replace("D", "E")) for l in lines[i + 1:i + 1 + n]])
        i += 1 + n
    return out

def same_points(lattice, oblique, klist, bands, label, seen):
    """k-points that are one point of the crystal must have the same eigenvalues: in "period" the pairs that
    differ by a vector of the reciprocal lattice; on the usual path the corners N and N1 (N2, N3) wherever one
    is the other inverted and moved by a vector of the reciprocal lattice (which the units of case.klist and
    the tables of WienX must have right, or the energies differ by tenths of a Ry)."""
    rows = [l for l in klist.splitlines() if l.strip() and not l.startswith("END")]
    if len(rows) != len(bands): return f"{len(rows)} k-points in case.klist_band, {len(bands)} in case.energy"
    ks = [(l[:10].strip(), [int(l[10 + 5 * i:15 + 5 * i]) / int(l[25:30]) for i in range(3)]) for l in rows]
    def off(a, b):
        n = min(len(a), len(b)) - 2   # the highest bands of two k-points need not be the same ones
        return max(abs(x - y) for x, y in zip(a[:n], b[:n]))
    if label == "period":
        worst = max(off(bands[0], bands[1]), off(bands[2], bands[3]))
        seen["period"] = max(seen.get("period", 0.0), worst)
        return f"a k-point moved by a vector of the reciprocal lattice has other energies, by {worst:.1e} Ry" if worst > 1e-5 else None
    rule = {"F": lambda h, k, l: (h + k) % 2 == 0 and (h + l) % 2 == 0, "B": lambda h, k, l: (h + k + l) % 2 == 0,
            "CXY": lambda h, k, l: (h + k) % 2 == 0, "CYZ": lambda h, k, l: (k + l) % 2 == 0,
            "CXZ": (lambda h, k, l: True) if oblique else (lambda h, k, l: (h + l) % 2 == 0)}.get(lattice, lambda h, k, l: True)
    first = {}
    for i, (name, k) in enumerate(ks):
        if name: first.setdefault(name, i)
    for name, i in first.items():
        base = name.rstrip("0123456789")
        if base == name or base not in first: continue
        j = first[base]
        total = [x + y for x, y in zip(ks[i][1], ks[j][1])]
        whole = [round(x) for x in total]
        # corners are rounded to 1/1000
        if max(abs(x - y) for x, y in zip(total, whole)) > 2.1e-3 or not rule(*whole): continue
        worst = off(bands[i], bands[j])
        seen["pairs"] = seen.get("pairs", 0) + 1; seen["pair"] = max(seen.get("pair", 0.0), worst)
        if worst > 5e-3: return f"the corners {base} and {name} are one point but for the inversion and the lattice, and differ by {worst:.1e} Ry"
    return None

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
    cell = [float(open(f"{d}/{c}.struct").read().splitlines()[3][10 * i:10 * i + 10]) for i in range(6)]
    cell[3:] = [x or 90.0 for x in cell[3:]]
    template = {"F": "fcc", "B": "bcc", "H": "hcp"}.get(lattice)
    cubic = len(set(cell[:3])) == 1 and cell[3:] == [90, 90, 90]
    if lattice == "P" and cubic: template = "simple_cubic"
    if lattice in ("F", "B") and not cubic: template = None
    paths = [("jump", generic())] + ([(template, open(f"{templates}/{template}.klist").read())] if template else [])
    if not template and sh(f"{new} kpath {c} -points 60", d)[0] == 0:
        paths.append(("usual", open(f"{d}/{c}.klist_band").read()))
    # a k-point and the same k-point moved by a vector of the reciprocal lattice, in the units of case.klist
    # (those of the conventional cell for F, B and C with right angles, else of the primitive cell)
    oblique = cell[3:] != [90, 90, 90]
    g = {"F": (1, 1, 1), "B": (1, 1, 0), "CXY": (1, 1, 0), "CYZ": (0, 1, 1), "CXZ": (1, 0, 0) if oblique else (1, 0, 1)}.get(lattice, (1, 0, 0))
    k0 = (1, 2, 3)
    paths.append(("period", "".join(f"{'':<10}{k[0]:5d}{k[1]:5d}{k[2]:5d}{8:5d}  2.0{'-8.00 8.00' if i == 0 else ''}\n"
                                    for i, k in enumerate([k0, tuple(x + 8 * y for x, y in zip(k0, g)), (0, 0, 0), tuple(8 * y for y in g)])) + "END\n"))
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
            if label in ("usual", "period"):
                problem = same_points(lattice, oblique, klist, energies(f"{d}/{c}.energy{spin}"), label, seen)
                if problem: bad.append(f"{label}{s}: {problem}")
            if label == "period": continue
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
            for k in ("pairs",): total[k] = total.get(k, 0) + seen.get(k, 0)
            for k in ("pair", "period"): total[k] = max(total.get(k, 0.0), seen.get(k, 0.0))
            if "pairs" in seen: print(f"{'':<24} usual path: {seen['pairs']} pairs of corners that are one point agree to {seen['pair']:.1e} Ry", flush=True)
            for b in bad: print("    " + b)
            failed += bool(bad)
    print(f"\n{len(jobs)} cases, {failed} with differences; {total['exact']} files of wienx spaghetti identical to the original's on the same "
          f"case.output1;\nafter wienx lapw1: {total['same']} of {total['whole']} files identical, largest difference of a number {total['delta']:.1e};\n"
          f"wienx bands (path, case.insp, lapw1, spaghetti): {total.get('step', 0)} files identical to those of the original run on its path and case.insp")
    print(f"a k-point moved by a vector of the reciprocal lattice: the energies of wienx lapw1 agree to {total.get('period', 0.0):.1e} Ry in every case;\n"
          f"corners of the usual paths that are one point (N and N1): {total.get('pairs', 0)} pairs, energies agree to {total.get('pair', 0.0):.1e} Ry")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
