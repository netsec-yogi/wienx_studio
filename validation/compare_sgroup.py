#!/usr/bin/env python3
"""Compare `wienx sgroup` with sgroup of WIEN2k 24.1 (built by build_sgroup_reference.sh).

usage: compare_sgroup.py WORKDIR [FILTER]

Cases: the example struct files of WIEN2k, si, gaas, the crystals of compare_dstart.py and all synthetic
structures of make_structs.py; each as it is and as written by `wienx struct expand` (lattice P, every
atom on its own; "+expanded"), and that again with the numbers taken from the names of the atoms
("+expanded+merged": atoms of one element are then one sort, the form a structure has before its symmetry
is known; with different names the atoms count as different, which is the rule of the program). And three structures for each of
the 230 space-group settings of the tables of the program, written by the example `space_group_cases` of
the crate (general positions, lattice P, every atom on its own; as tabulated, with the origin shifted, with
the axes permuted); for these the group found is also compared with the group the structure was made from.
Positions moved by amounts around the tolerance ("+noise": up to 3e-5, every second structure only up to
3e-6) make the comparisons against the tolerance fall close; files that cannot be used (an atom twice, a
cut file, an unknown lattice, an angle of 180 degrees) must be refused by both.
Every struct file the programs write is given to both once more ("+again"): that is the input in all the
centred settings (F, B, CXY, CYZ, CXZ, R, H), and a file that agrees with its space group.
The original is called as
`x sgroup` calls it (tolerance 0.00001): once for the report, once for the struct file. Both files must
be the same byte for byte. Where the original stops, WienX must stop with the same message. One difference is
accepted and counted as "explained": operations that are not a group, which WienX refuses and the original
writes as P1 with more than one operation.
With TOL=NUMBER in the environment both use that tolerance instead (`-set-TOL=NUMBER`, `wienx sgroup -tol NUMBER`).

With GOLDEN=DIRECTORY in the environment the input and the files of the original are kept for the cases
named in GOLDEN_CASES (the test `golden` of the crate wienx-sgroup reads them).
"""
import os, re, shutil, subprocess, sys, zlib
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds

work, here, new = ds.work, ds.here, ds.new
only = sys.argv[2] if len(sys.argv) > 2 else ""
TOL = os.environ.get("TOL", "0.00001")  # as text: both programs read it themselves
original = os.environ.get("SGROUP_REF", f"{here}/../.reference/sgroup_O0/sgroup")

def sources():
    out = {}
    examples = os.path.realpath(f"{here}/../../wien2k-src/example_struct_files")
    for f in sorted(os.listdir(examples)):
        if f.endswith(".struct"): out["x_" + f[:-7].lower()] = open(f"{examples}/{f}", encoding="latin-1").read()
    for base in ("si", "gaas"): out[base] = open(f"{here}/reference/{base}/{base}.struct").read()
    for name, crystal in ds.CRYSTALS.items(): out[name] = ds.struct(name, *crystal)
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    for f in sorted(os.listdir(f"{work}/structs")): out[f[:-7]] = open(f"{work}/structs/{f}").read()
    made = f"{work}/sgroup_cases"; shutil.rmtree(made, ignore_errors=True)
    subprocess.run([f"{os.path.dirname(new)}/examples/space_group_cases", made], check=True, capture_output=True)
    for f in sorted(os.listdir(made)): out[f[:-7]] = open(f"{made}/{f}").read()
    return {k: v for k, v in out.items() if only in k}

GOLDEN_CASES = ("si+expanded+merged", "x_mos2", "x_b12", "si+noise", "g015_04_05_2", "g141_15_18_1", "g167_23_03_2", "x_yfe2+noise")

def keep(job, text, o, failed):
    d = f"{os.environ['GOLDEN']}/{job.replace('+', '_')}"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(f"{d}/c.struct", "w", encoding="latin-1").write(text)
    if failed: open(f"{d}/c.error", "w").write(failed + "\n")
    else:
        for name in ("outputsgroup", "struct_sgroup"): shutil.copy(f"{o}/c.{name}", f"{d}/c.{name}")

def first_difference(x, y):
    x, y = x.splitlines(), y.splitlines()
    i = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
    return f"line {i + 1}: {x[i][:60] if i < len(x) else b''!r} / {y[i][:60] if i < len(y) else b''!r}"

def one(job, text):
    top = f"{work}/sgroup_{job}"; shutil.rmtree(top, ignore_errors=True)
    o, w = f"{top}/o", f"{top}/w"
    for d in (o, w):
        os.makedirs(d); open(f"{d}/c.struct", "w", encoding="latin-1").write(text)
    a = subprocess.run([original, "-wi", "c.struct", f"-set-TOL={TOL}", "c.outputsgroup"], cwd=o, capture_output=True, timeout=600)
    a2 = subprocess.run([original, "-wi", "c.struct", "-wo", "c.struct_sgroup", f"-set-TOL={TOL}"], cwd=o, capture_output=True, timeout=600)
    b = subprocess.run([new, "sgroup", "c", "-tol", TOL], cwd=w, capture_output=True, timeout=600)
    said = lambda r: ((r.stderr + r.stdout).decode(errors="replace").strip().splitlines() or [""])[-1][:110]
    if a.returncode != 0 or a2.returncode != 0:
        theirs = said(a if a.returncode else a2)
        if os.environ.get("GOLDEN") and job in GOLDEN_CASES: keep(job, text, o, theirs)
        if b.returncode == 0: return job, "DIFFERENT END", f"original stops ({theirs}), wienx does not"
        ours = said(b)
        if theirs and theirs not in (b.stderr + b.stdout).decode(errors="replace"): return job, "DIFFERENT MESSAGE", f"{theirs} / {ours}"
        shutil.rmtree(top); return job, "stopped", theirs
    if b.returncode != 0:
        # Operations that are not a group (tolerance too large for the structure): the original goes on as point
        # group 1 with all of them, reads past the table of that group and writes P1 with several operations if
        # the memory there happens to fit; WienX refuses (finding D-28 in docs/NUMERICAL_ALGORITHMS.md).
        report = open(f"{o}/c.outputsgroup", encoding="latin-1").read()
        count = re.search(r"Number of symmetry operations: (\d+)", report)
        if b"are not a point group" in b.stderr + b.stdout and "space group: 1 (P 1)" in report and count and int(count.group(1)) > 1:
            return job, "explained", f"not a group: the original writes P1 with {count.group(1)} operations, wienx refuses"
        return job, "DIFFERENT END", f"wienx stops: {said(b)}"
    if os.environ.get("GOLDEN") and job in GOLDEN_CASES: keep(job, text, o, None)
    bad, lines = [], 0
    for name in ("outputsgroup", "struct_sgroup"):
        x, y = (open(f"{d}/c.{name}", "rb").read() for d in (o, w))
        lines += len(x.splitlines())
        if x != y: bad.append(f"{name} {first_difference(x, y)}")
    if bad: return job, "DIFFERENT", "; ".join(bad)
    made_from = text.splitlines()[0].split(" / ")[-1].split(" ")[0] if job[:1] == "g" and job[1:4].isdigit() else None
    found = next(l for l in open(f"{w}/c.outputsgroup") if l.startswith("Number and name of space group:")).split()[6]
    again = open(f"{w}/c.struct_sgroup", encoding="latin-1").read()
    shutil.rmtree(top)
    return job, "identical", (lines, made_from, found, again)

def noisy(job, text):
    state = [zlib.crc32(job.encode())]
    size = 3e-6 if state[0] % 2 else 3e-5
    def move(m):
        state[0] = (state[0] * 1103515245 + 12345) % 2**31
        return f"{m.group(1)}{float(m.group(2)) + size * (state[0] / 2**30 - 1):10.8f}"
    return re.sub(r"([XYZ]=)([ 0-9.-]{10})", move, text)

def broken(job, text):
    l = text.split("\n")
    yield "+twice", "\n".join(l[:2] + l[2:4] + l[4:10] + l[4:]).replace(l[1], l[1][:27] + f"{int(l[1][27:30]) + 1:3}" + l[1][30:], 1)
    yield "+cut", "\n".join(l[:9]) + "\n"
    yield "+lattice", text.replace(l[1], "X" + l[1][1:], 1)
    yield "+flat", text.replace(l[3], l[3][:30] + "180.000000" + l[3][40:], 1)

def case(arg):
    job, text = arg
    out = [one(job, text)]
    if not (job[:1] == "g" and job[1:4].isdigit()):
        out.append(one(job + "+noise", noisy(job, text)))
        if zlib.crc32(job.encode()) % 8 == 0: out += [one(job + tag, t) for tag, t in broken(job, text)]
    if out[0][1] == "identical": out.append(one(job + "+again", out[0][2][3]))
    if job[:1] == "g" and job[1:4].isdigit(): return out
    d = f"{work}/sgroup_expand_{job}"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(f"{d}/c.struct", "w", encoding="latin-1").write(text)
    e = subprocess.run([new, "struct", "expand", "c.struct"], cwd=d, capture_output=True, timeout=600)
    shutil.rmtree(d)
    if e.returncode == 0:
        out.append(one(job + "+expanded", e.stdout.decode("latin-1")))
        if out[-1][1] == "identical": out.append(one(job + "+expanded+again", out[-1][2][3]))
        merged = re.sub(r"(?m)^(..)........( NPT=)", r"\1        \2", e.stdout.decode("latin-1"))
        out.append(one(job + "+expanded+merged", merged))
        if out[-1][1] == "identical": out.append(one(job + "+expanded+merged+again", out[-1][2][3]))
    return out

def main():
    if not os.path.exists(original): sys.exit(f"{original} is missing: run validation/build_sgroup_reference.sh")
    todo = sources()
    with ThreadPoolExecutor(12) as pool: results = [r for rs in pool.map(case, todo.items()) for r in rs]
    kinds = {}
    lattices = {}
    for job, kind, detail in results:
        if kind == "identical" and job.endswith("+again"):
            l = detail[3].splitlines()[1][:4].strip(); lattices[l] = lattices.get(l, 0) + 1
    for job, kind, detail in results:
        kinds.setdefault(kind, []).append(job)
        if kind not in ("identical", "stopped"): print(f"{kind:17} {job}: {detail}")
    stopped = {}
    for job, kind, detail in results:
        if kind == "stopped": stopped.setdefault(detail, []).append(job)
    for message, jobs in sorted(stopped.items()): print(f"stopped by both ({len(jobs)}): {message}   e.g. {jobs[0]}")
    lines = sum(d[0] for _, k, d in results if k == "identical")
    made = [(job, d[1], d[2]) for job, k, d in results if k == "identical" and d[1]]
    other = [f"{job}: {found} instead of {wanted}" for job, wanted, found in made if wanted != found]
    if made: print(f"structures made from a space group: {len(made)}, of them found as another group: {len(other)}" + "".join("\n  " + o for o in other[:20]))
    print("lattice types of the struct files given once more: " + ", ".join(f"{k} {v}" for k, v in sorted(lattices.items())))
    print(f"space groups found in all identical cases: {len({d[2] for _, k, d in results if k == 'identical'})} of 230")
    print(f"{len(results)} cases: " + ", ".join(f"{len(v)} {k}" for k, v in sorted(kinds.items())) + f"; {lines} lines compared in the identical cases")
    sys.exit(0 if set(kinds) <= {"identical", "stopped", "explained"} else 1)

if __name__ == "__main__": main()
