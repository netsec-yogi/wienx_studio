#!/usr/bin/env python3
"""Compare `wienx lapw2 -qtl` and `wienx tetra` with lapw2 and tetra of WIEN2k 24.1.

usage: compare_tetra.py WORKDIR CASEDIR...

Each CASEDIR is the directory of a converged calculation of WIEN2k. In a copy the original writes the partial
charges (`x lapw2 -qtl`, with -c for a complex case, for each spin of a spin-polarized one) and so does
`wienx lapw2 -qtl`: case.qtl must be the same byte for byte, also with every other decomposition of the p and d
charges set for all atoms in case.struct (ISPLIT 0, 1, 3, 5, 6, 8, -2; first spin only). Then, from the file of the original, for several
versions of case.int, `x tetra` and `wienx tetra` each write their files, which must be the same byte for byte:
case.dos1, case.dos1ev, further dosN for more than seven columns, case.dossum, case.dossumev (with up/dn).

Versions of case.int: every column of the first atom with the total and the interstitial, smoothed, with sums
(two files of columns); a coarse mesh without smoothing; Gaussians; Lorentzians; both; the tetrahedra around
one k-point; an uneven step and a range that ends above the bottom of the highest band; a second line with
three numbers only (the original then takes the first number of the third line as the smoothing).
One difference is counted apart: the heading of the interstitial column. The original takes its three
characters from memory that it sets only afterwards (docs/NUMERICAL_ALGORITHMS.md, D-30), here three NUL
bytes; `wienx tetra` writes blanks.
Last, `wienx dos CASE -numk 300` (one step, on a k-mesh of its own): the original then makes the same mesh
(`x kgen`), its eigenvectors (`x lapw1`), `x lapw2 -qtl` and `x tetra` with the case.int that WienX wrote.
case.klist and case.kgen must be the same byte for byte; case.qtl and the files of tetra are compared as
numbers, because the eigenvectors of the two lapw1 differ in their last digits (DECISIONS D-017): how many are
identical nevertheless is counted (but for the zero bytes of defect D-30), and the largest difference of a
number is printed. The files of the mesh
of the cycle must be as before.
JOBS in the environment: cases at the same time (3).
DE in the environment: `wienx dos -numk 300 -de DE` instead, a fixed upper limit of the eigenvalues in Ry above the
Fermi energy for every case (without it wienx dos raises the limit of case.in1 only where the curves need it).
"""
import json, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

here = os.path.dirname(os.path.abspath(__file__)); work = os.path.abspath(sys.argv[1])
root = f"{here}/../.reference/wienroot"; new = os.environ.get("WIENX_BIN") or f"{here}/../target/release/wienx"
env = dict(os.environ, WIENROOT=root, PATH=f"{root}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat", OMP_NUM_THREADS="2")

def sh(command, d):
    r = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + command], cwd=d, env=env, capture_output=True, text=True, timeout=3600)
    return r.returncode, r.stdout + r.stderr

def versions(atoms, columns):
    first = "".join(f"    1 {c:4d}   x\n" for c in range(1, columns + 1))
    return {
        "columns": f"t\n -1.00 0.002 1.500 0.003   # mesh\n {columns + 2:2d}    N   0.000           # cases\n    0    1   total\n{first}  {atoms + 1:3d}    1   interstitial\nSUM: 2 3    # sums\n2 3 4\n1 {columns + 2}\n",
        "coarse": "t\n -0.50 0.010 1.200 0.000\n  2    N   0.000\n    0    1   total\n    1    1   tot\nSUM: 0 2\n",
        "gauss": f"t\n -0.50 0.004 1.000 0.000\n  3    G   0.010\n    0    1   total\n    1    2   s\n  {atoms:3d}    3   p\n",
        "lorentz": "t\n -0.50 0.004 1.000 0.008\n  2    L   0.020\n    0    1   total\n    1    3   p\n",
        "both": "t\n -0.50 0.004 1.000 0.000\n  2    B   0.010 0.005\n    0    1   total\n    1    1   tot\nSUM: 1 2\n1 2\n",
        "one_k": "t\n -0.50 0.002 1.000 0.003\n  2    N   0.000   KSEL=2  # around one k-point\n    0    1   total\n    1    1   tot\n",
        "uneven": "t\n -0.3137 0.00173 9.000 0.0041\n  2    N   0.000\n    0    1   total\n    1    4   d\n",
        "three": "t\n -0.50 0.002 1.000\n  0.004\n  2    N   0.000\n    0    1   total\n    1    1   tot\n",
    }

def numbers(text):
    found = []
    for word in text.split():
        try: found.append(float(word))
        except ValueError: pass
    return found

def case(source):
    c = os.path.basename(source.rstrip("/")); name = os.path.basename(os.path.dirname(os.path.dirname(source.rstrip("/")))) + "_" + c
    top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True)
    shutil.copytree(source, d, ignore=lambda _, names: [n for n in names if "broyd" in n or n.endswith(".old")])
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    spins = ["up", "dn"] if os.path.exists(f"{d}/{c}.vspup") and os.path.getsize(f"{d}/{c}.vspup") else [""]
    bad, same, defect = [], 0, 0
    for spin in spins:
        s = f"-{spin}" if spin else ""
        code, out = sh(f"x lapw2 -qtl {complex_} {s}", d)
        if code or not os.path.exists(f"{d}/{c}.qtl{spin}") or not os.path.getsize(f"{d}/{c}.qtl{spin}"):
            bad.append(f"lapw2 -qtl{s} of the original: {out.strip()[-150:]}"); continue
        original = open(f"{d}/{c}.qtl{spin}").read(); os.remove(f"{d}/{c}.qtl{spin}")
        code, out = sh(f"{new} lapw2 {c} -qtl {complex_} {s}", d)
        mine = open(f"{d}/{c}.qtl{spin}").read() if os.path.exists(f"{d}/{c}.qtl{spin}") else ""
        if code: bad.append(f"wienx lapw2 -qtl{s}: {out.strip()[-200:]}")
        elif mine == original: same += 1
        else:
            a, b = original.splitlines(), mine.splitlines()
            lines = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
            bad.append(f"{c}.qtl{spin} differs in {lines} of {len(a)} lines")
            for tag, text in (("original", original), ("wienx", mine)): open(f"{top}/{c}.qtl{spin}.{tag}", "w").write(text)
        open(f"{d}/{c}.qtl{spin}", "w").write(original)
        qtl = original.splitlines()
        atoms = int(qtl[3][35:38]); columns = qtl[4][31:].strip().count(",") + 1
        for label, text in versions(atoms, columns).items():
            open(f"{d}/{c}.int", "w").write(text)
            results = []
            for run in (f"x tetra {s}", f"{new} tetra {c} {s}"):
                for f in os.listdir(d):
                    if f.startswith(f"{c}.dos"): os.remove(f"{d}/{f}")
                code, out = sh(run, d)
                results.append(({f: open(f"{d}/{f}").read() for f in sorted(os.listdir(d)) if f.startswith(f"{c}.dos")}, code, out))
            (old, _, o1), (mine, code, o2) = results
            if not old or "LEGAL END TETRA" not in o1:
                if code == 0: bad.append(f"{label}{s}: the original stops ({o1.strip()[-80:]}), wienx tetra does not")
                continue
            if code: bad.append(f"{label}{s}: wienx tetra: {o2.strip()[-200:]}"); continue
            for f in sorted(set(old) | set(mine)):
                if old.get(f) == mine.get(f): same += 1
                elif f in old and f in mine and old[f].replace("\0", " ") == mine[f]: defect += 1
                else:
                    bad.append(f"{label}{s}: {f} differs")
                    for tag, files in (("original", old), ("wienx", mine)): open(f"{top}/{label}_{f}.{tag}", "w").write(files.get(f, ""))
    struct = open(f"{d}/{c}.struct").read(); spin = spins[0]; s = f"-{spin}" if spin else ""
    for split in (0, 1, 3, 5, 6, 8, -2):
        open(f"{d}/{c}.struct", "w").write(re.sub(r"ISPLIT=..", f"ISPLIT={split:2d}", struct))
        texts = []
        for run in (f"x lapw2 -qtl {complex_} {s}", f"{new} lapw2 {c} -qtl {complex_} {s}"):
            if os.path.exists(f"{d}/{c}.qtl{spin}"): os.remove(f"{d}/{c}.qtl{spin}")
            code, out = sh(run, d)
            texts.append(open(f"{d}/{c}.qtl{spin}").read() if os.path.exists(f"{d}/{c}.qtl{spin}") else f"no file: {out.strip()[-150:]}")
        if texts[0] == texts[1] and not texts[0].startswith("no file"): same += 1
        else:
            a, b = texts[0].splitlines(), texts[1].splitlines()
            bad.append(f"ISPLIT {split}: {c}.qtl{spin} differs in {sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))} of {len(a)} lines")
            for tag, text in zip(("original", "wienx"), texts): open(f"{top}/split{split}_{c}.qtl{spin}.{tag}", "w").write(text)
    # one step on a mesh of its own
    open(f"{d}/{c}.struct", "w").write(struct)
    kept = [f"{c}.klist", f"{c}.kgen"] + [f"{c}.{e}{spin}" for spin in spins for e in ("energy", "vector")]
    before = {f: open(f"{d}/{f}", "rb").read() for f in kept}
    code, out = sh(f"{new} dos {c} -numk 300" + (f" -de {os.environ['DE']}" if os.environ.get("DE") else ""), d)
    dense = {"same": 0, "close": 0, "delta": 0.0, "raised": False}
    if code: bad.append(f"wienx dos -numk: {out.strip()[-200:]}")
    else:
        if any(open(f"{d}/{f}", "rb").read() != b for f, b in before.items()): bad.append("wienx dos -numk: the files of the mesh of the cycle are not as before")
        names = [(f"{c}.klist_dos", f"{c}.klist"), (f"{c}.kgen_dos", f"{c}.kgen")]
        for spin in spins:
            names += [(f"{c}.qtl{spin}_dos", f"{c}.qtl{spin}")] + [(f, f) for f in sorted(os.listdir(d)) if f.startswith(f"{c}.dos") and f.endswith(spin if spin else ("v", "1", "2", "3", "4", "5", "6", "7", "8", "9", "m")) and not f.endswith("json")]
        mine = {a: open(f"{d}/{a}").read() for a, _ in names}
        code, out = sh(f"printf '300\n0\n' | x kgen", d)
        # the limit of the eigenvalues that wienx dos chose (raised where the curves would end below 8 eV): the
        # user of the original writes it into the last line of case.in1
        limit = json.load(open(f"{d}/{c}.dos.json"))["eigenvalues_above_fermi_ry"]
        in1 = f"{d}/{c}.in1{'c' if complex_ else ''}"; lines = open(in1).read().split("\n")
        at = next(i for i, l in enumerate(lines) if l.startswith("K-VECTORS FROM UNIT"))
        words = lines[at][20:].split()
        dense["raised"] = float(words[2]) != limit
        lines[at] = f"{lines[at][:20]}{words[0]}   {words[1]}   {limit}   {words[3]}   emin / de (emax=Ef+de) / nband"
        open(in1, "w").write("\n".join(lines))
        for spin in spins:
            s = f"-{spin}" if spin else ""
            code, out = sh(f"x lapw1 {complex_} {s}", d)
        for spin in spins:
            s = f"-{spin}" if spin else ""
            code, out = sh(f"x lapw2 -qtl {complex_} {s} && x tetra {s}", d)
            if "LEGAL END TETRA" not in out: bad.append(f"dense mesh{s}: the original: {out.strip()[-120:]}")
        for a, b in names:
            theirs = open(f"{d}/{b}").read().replace("\0", " ") if os.path.exists(f"{d}/{b}") else ""
            if mine[a] == theirs: dense["same"] += 1; continue
            if "klist" in a or "kgen" in a: bad.append(f"dense mesh: {a} differs"); continue
            x, y = numbers(mine[a]), numbers(theirs)
            if len(x) != len(y) or not x: bad.append(f"dense mesh: {a} has other numbers than {b} of the original"); continue
            delta = max(abs(p - q) for p, q in zip(x, y)); dense["delta"] = max(dense["delta"], delta); dense["close"] += 1
            # a partial charge has five decimals, a density of states is in states/Ry
            if delta > (2e-5 if "qtl" in a else 2e-2): bad.append(f"dense mesh: {a} differs by {delta:.1e}"); open(f"{top}/{a}.wienx", "w").write(mine[a])
    if not bad: shutil.rmtree(top)
    return name, bad, same, defect, dense

def main():
    os.makedirs(work, exist_ok=True); total = failed = defects = 0; mesh = {"same": 0, "close": 0, "delta": 0.0}
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, same, defect, dense in pool.map(case, [os.path.abspath(a) for a in sys.argv[2:]]):
            print(f"{name:<24} {'ok' if not bad else 'DIFFERENT'}  {same} files identical, {defect} but for the heading of defect D-30; "
                  f"own mesh{' (more eigenvalues than case.in1 asks for)' if dense['raised'] else ''}: {dense['same']} identical, {dense['close']} within {dense['delta']:.1e}", flush=True)
            mesh["same"] += dense["same"]; mesh["close"] += dense["close"]; mesh["delta"] = max(mesh["delta"], dense["delta"])
            for b in bad: print("    " + b)
            total += same; failed += bool(bad); defects += defect
    print(f"\n{len(sys.argv) - 2} cases, {failed} with differences; {total} files identical to those of the original,\n"
          f"{defects} more but for three bytes of the heading of the interstitial column (defect D-30 of the original);\n"
          f"wienx dos -numk 300 against the original's chain on the same mesh: {mesh['same']} files identical, {mesh['close']} more equal as numbers "
          f"(largest difference {mesh['delta']:.1e})")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
