#!/usr/bin/env python3
"""Compare bands weighted by partial charges ("fat bands") with WIEN2k 24.1: `x lapw2 -band -qtl` and
`x spaghetti` with atoms in case.insp against `wienx lapw2 -band` and `wienx spaghetti`.

usage: compare_fatbands.py WORKDIR CASEDIR...

Each CASEDIR is the directory of a converged calculation of WIEN2k. In a copy the original computes the
eigenvectors on a path with a jump (`x lapw1 -band`, each spin) and their partial charges
(`x lapw2 -band -qtl`); `wienx lapw2 -band` on the same eigenvectors must write the same case.qtl, byte for
byte. Then, with the case.qtl of the original, `x spaghetti` and `wienx spaghetti` run for several versions
of case.insp and must leave the same case.spaghetti_ene and case.bands.agr, byte for byte: every column of
the first atom (so every heading of the title: s, p, PX, DZ2, DX2Y2+DXY, ...), two atoms together, an atom
with what lies between the spheres, another size with a power, and energies in Ry with a range of bands.
With `wienx bands CASE -atom 1 -part p` (one step) the original then runs on the path and case.insp that it
wrote and must leave the same files; the files of the k-mesh must be as before.
JOBS in the environment: cases at the same time (3).
"""
import os, shutil, sys
from concurrent.futures import ThreadPoolExecutor
work = os.path.abspath(sys.argv[1])
import compare_bands as cb

sh, new = cb.sh, cb.new

def versions(fermi, atoms, columns):
    plain = cb.insp(fermi, 0).splitlines(keepends=True); other = cb.insp(fermi, 1).splitlines(keepends=True)
    at = next(i for i, l in enumerate(plain) if l.startswith("0      1    0.2"))
    def with_atoms(lines, rows):
        return "".join(lines[:at] + [r + "\n" for r in rows] + lines[at + 1:])
    found = {f"column{j}": with_atoms(plain, [f"1      {j}    0.2                    # jatom, jcol, size"]) for j in range(1, columns + 1)}
    second = 2 if atoms > 1 else atoms + 1
    found["two"] = with_atoms(plain, ["1  2  0.3", f"{second}  1  0.3"])
    found["between"] = with_atoms(plain, [f"{atoms}  1  0.25", f"{atoms + 1}  1  0.25"])
    found["power"] = with_atoms(plain, ["1  1  0.5  2.0"])
    found["ry"] = with_atoms(other, [f"{atoms}  3  0.4"])
    return found

def case(source):
    c = os.path.basename(source.rstrip("/")); name = os.path.basename(os.path.dirname(os.path.dirname(source.rstrip("/")))) + "_" + c
    top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True)
    shutil.copytree(source, d, ignore=lambda _, names: [n for n in names if "broyd" in n or n.endswith(".old")])
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    spins = ["up", "dn"] if os.path.exists(f"{d}/{c}.vspup") and os.path.getsize(f"{d}/{c}.vspup") else [""]
    import re
    fermi = float(re.findall(r":FER.*=\s*(-?[\d.]+)", open(f"{d}/{c}.scf").read())[-1])
    mesh = [f"{c}.{e}{spin}" for spin in spins for e in ("energy", "vector", "output1", "scf1")]
    before = {f: open(f"{d}/{f}", "rb").read() for f in mesh if os.path.exists(f"{d}/{f}")}
    for f in before: shutil.copy(f"{d}/{f}", f"{d}/{f}.kept")
    bad, same = [], {"qtl": 0, "files": 0, "step": 0}
    open(f"{d}/{c}.klist_band", "w").write(cb.generic())
    for spin in spins:
        s = f"-{spin}" if spin else ""
        code, out = sh(f"x lapw1 -band {complex_} {s}", d)
        if code or "LAPW1 END" not in out: return name, [f"lapw1{s} of the original: {out.strip()[-120:]}"], same
    for spin in spins:
        s = f"-{spin}" if spin else ""; qtl = f"{d}/{c}.qtl{spin}"
        if os.path.exists(qtl): os.remove(qtl)
        code, out = sh(f"x lapw2 -band -qtl {complex_} {s}", d)
        if not os.path.exists(qtl) or not os.path.getsize(qtl): bad.append(f"lapw2 -band -qtl{s} of the original: {out.strip()[-120:]}"); continue
        original = open(qtl).read(); os.remove(qtl)
        code, out = sh(f"{new} lapw2 {c} -band {complex_} {s}", d)
        mine = open(qtl).read() if os.path.exists(qtl) else ""
        if code: bad.append(f"wienx lapw2 -band{s}: {out.strip()[-200:]}")
        elif mine == original: same["qtl"] += 1
        else:
            a, b = original.splitlines(), mine.splitlines()
            bad.append(f"{c}.qtl{spin} differs in {sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))} of {len(a)} lines")
            open(f"{top}/{c}.qtl{spin}.wienx", "w").write(mine)
        open(qtl, "w").write(original)
        head = original.splitlines(); atoms = int(head[3][35:38]); columns = head[4][31:].strip().count(",") + 1
        files = [f"{c}.spaghetti{spin}_ene", f"{c}.bands{spin}.agr"]
        for label, text in versions(fermi, atoms, columns).items():
            open(f"{d}/{c}.insp", "w").write(text)
            results = []
            for run in (f"x spaghetti {s}", f"{new} spaghetti {c} {s}"):
                for f in files:
                    if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
                code, out = sh(run, d)
                results.append([open(f"{d}/{f}", errors="replace").read() if os.path.exists(f"{d}/{f}") else None for f in files] + [out])
            for f, o, m in zip(files, results[0], results[1]):
                if o is not None and o == m and "error reading QTLs" not in results[0][2]: same["files"] += 1
                else:
                    bad.append(f"{label}{s}: {f} differs" + ("" if m is not None else f" ({results[1][2].strip()[-150:]})"))
                    for tag, t in (("original", o), ("wienx", m)): open(f"{top}/{label}_{f}.{tag}", "w").write(t or "")
    # the whole in one step
    for f in before: shutil.move(f"{d}/{f}.kept", f"{d}/{f}")
    for f in (f"{c}.klist_band", f"{c}.insp"): os.remove(f"{d}/{f}")
    code, out = sh(f"{new} bands {c} -points 50 -atom 1 -part p -corners 'GAMMA 0 0 0, X 1 0 0, M 1 1 0 | Z 0 0 1/2, GAMMA 0 0 0'", d)
    if code: bad.append(f"wienx bands -atom: {out.strip()[-200:]}")
    else:
        if any(not os.path.exists(f"{d}/{f}") or open(f"{d}/{f}", "rb").read() != b for f, b in before.items()):
            bad.append("wienx bands -atom: the files of the k-mesh are not as before")
        files = [f"{c}.{e}" for spin in spins for e in (f"spaghetti{spin}_ene", f"bands{spin}.agr")]
        mine = {f: open(f"{d}/{f}").read() for f in files}
        for f in files: os.remove(f"{d}/{f}")
        for spin in spins:
            s = f"-{spin}" if spin else ""
            code, out = sh(f"x lapw1 -band {complex_} {s}", d)
        for spin in spins:
            s = f"-{spin}" if spin else ""
            code, out = sh(f"x lapw2 -band -qtl {complex_} {s} && x spaghetti {s}", d)
            if code: bad.append(f"one step{s}: the original: {out.strip()[-120:]}")
        for f in files:
            if os.path.exists(f"{d}/{f}") and open(f"{d}/{f}").read() == mine[f]: same["step"] += 1
            else: bad.append(f"one step: {f} differs"); open(f"{top}/step_{f}.wienx", "w").write(mine[f])
    if not bad: shutil.rmtree(top)
    return name, bad, same

def main():
    os.makedirs(work, exist_ok=True); total = {"qtl": 0, "files": 0, "step": 0}; failed = 0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, same in pool.map(case, [os.path.abspath(a) for a in sys.argv[2:]]):
            print(f"{name:<24} {'ok' if not bad else 'DIFFERENT'}  case.qtl {same['qtl']}, files of spaghetti {same['files']}, one step {same['step']}", flush=True)
            for b in bad: print("    " + b)
            for k in total: total[k] += same[k]
            failed += bool(bad)
    print(f"\n{len(sys.argv) - 2} cases, {failed} with differences; identical to the original's: {total['qtl']} case.qtl on the path, "
          f"{total['files']} files of spaghetti with weights,\n{total['step']} files of wienx bands -atom (one step)")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
