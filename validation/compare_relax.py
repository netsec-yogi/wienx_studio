#!/usr/bin/env python3
"""Forces in the cycle and the optimization of positions: WienX against run_lapw -fc of WIEN2k and against
energy differences.

usage: compare_relax.py WORKDIR [cycle|difference|methods ...]

cycle       `wienx scf -fc` and `run_lapw -fc` of the original from the same initialisation (wienx init):
            number of iterations, total energy and the lines :FOR, :FGL and :FCHECK of the last iteration.
difference  the force against the energy: the silicon atom of a distorted SiGe cell is moved by +-0.002 of
            the lattice constant along (111); the difference of the two total energies against the force
            at the middle times the distance (central difference; the third-order term is below 1e-4 of it).
methods     `wienx calculate -positions` with bfgs, lbfgs and cg on a cell with six free coordinates: all
            three have to reach forces below the threshold at the same bond (a quarter of the diagonal).

Each program runs with 2 threads; at most four calculations at the same time.
"""
import json, os, pathlib, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

here = pathlib.Path(__file__).resolve().parent
sys.argv, argv = [sys.argv[0], str(pathlib.Path(sys.argv[1]).resolve() / "tmp")], sys.argv
import compare_dstart as ds

wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(argv[1]).resolve()
parts = argv[2:] or ["cycle", "difference", "methods"]
A = 10.26
env = dict(os.environ, OMP_NUM_THREADS="2")
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat")
failed = []


def cell(name, si, ge):
    d = work / name / "case"
    shutil.rmtree(work / name, ignore_errors=True); d.mkdir(parents=True)
    (d / "case.struct").write_text(ds.struct("sige", "F", (A, A, A, 90, 90, 90), [("Si", 14, 2.0, 1e-4, [si]), ("Ge", 32, 2.0, 5e-5, [ge])]))
    return d


def run(d, *args, original=False):
    if original:
        out = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(args)], cwd=d, env=ref, capture_output=True, text=True)
    else:
        out = subprocess.run([wienx, *args], cwd=d, env=env, capture_output=True, text=True)
    if out.returncode != 0: raise RuntimeError(f"{d}: {' '.join(map(str, args))}\n{out.stdout[-2000:]}{out.stderr[-2000:]}")
    return out.stdout


def last(d, label):
    lines = [l for l in (d / "case.scf").read_text().splitlines() if l.startswith(label)]
    return lines[-1]


def numbers(line): return [float(x) for x in re.findall(r"-?\d+\.\d+", line.split(":", 2)[2] if line.count(":") > 1 else line)]


def check(what, ok, text):
    print(("ok      " if ok else "DIFFERS ") + what + ": " + text, flush=True)
    if not ok: failed.append(what)


def cycle():
    ours, theirs = cell("cycle_wienx", (.13, .13, .13), (-.1, -.1, -.1)), cell("cycle_wien2k", (.13, .13, .13), (-.1, -.1, -.1))
    for d in (ours, theirs): run(d, "init", "case", "-numk", "200")
    limits = ["-fc", "0.1", "-ec", "0.000001", "-cc", "0.00001", "-i", "60"]
    with ThreadPoolExecutor(2) as pool:
        a = pool.submit(run, ours, "scf", "case", *limits)
        b = pool.submit(run, theirs, "run_lapw", *limits, original=True)
        a.result(); b.result()
    count = [(d / "case.scf").read_text().count(":ITE") for d in (ours, theirs)]
    check("cycle: iterations", count[0] == count[1], f"{count[0]} and {count[1]}")
    check("cycle: total energy", last(ours, ":ENE") == last(theirs, ":ENE"), last(ours, ":ENE").split("=")[1].strip())
    worst, lines = 0.0, 0
    for label in (":FOR001", ":FOR002", ":FGL001", ":FGL002", ":FCHECK"):
        x, y = last(ours, label), last(theirs, label)
        if ("total forces" in x) != ("total forces" in y) or (label != ":FCHECK" and "total forces" not in x):
            check(f"cycle: {label}", False, f"\n  {x}\n  {y}"); continue
        worst = max(worst, max(abs(p - q) for p, q in zip(numbers(x), numbers(y)))); lines += 1
    check("cycle: force lines", lines == 5 and worst < 5e-8, f"{lines} lines of total forces, largest difference {worst:.1e} mRy/bohr")


def difference():
    step = 0.002
    dirs = [cell(f"difference_{n}", (.13 + s * step,) * 3, (-.1, -.1, -.1)) for n, s in (("minus", -1), ("middle", 0), ("plus", 1))]

    def one(d):
        run(d, "init", "case", "-numk", "200")
        run(d, "scf", "case", "-fc", "0.1", "-ec", "0.000001", "-cc", "0.00001", "-i", "60")
        return float(last(d, ":ENE").split("=")[1]), numbers(last(d, ":FGL001"))[1:4], numbers(last(d, ":FCHECK"))
    with ThreadPoolExecutor(3) as pool: (em, fm, _), (_, f0, total), (ep, fp, _) = pool.map(one, dirs)
    moved = 2 * step * A                       # per Cartesian component, bohr
    from_energy = -(ep - em) / moved * 1000 / 3  # mRy/bohr per component, the three being equal
    relative = abs(from_energy - f0[0]) / abs(f0[0])
    check("difference: force against energy", relative < 5e-3,
          f"force {f0[0]:.4f} mRy/bohr, from the energies {from_energy:.4f} ({relative:.2e} apart); sum of the forces over the cell {total[0]:.4f}")


def methods():
    names = ["bfgs", "lbfgs", "cg"]
    dirs = [cell(f"methods_{m}", (.13, .115, .14), (-.10, -.11, -.095)) for m in names]

    def one(pair):
        m, d = pair
        run(d, "calculate", "case", "-events", "../events.jsonl", "-positions", m, "-fmax", "1", "-init", "-numk", "60", "-scf", "-i", "40")
        events = [json.loads(l) for l in (d.parent / "events.jsonl").read_text().splitlines()]
        return [e for e in events if e["event"] == "relaxation"][-1]
    with ThreadPoolExecutor(3) as pool: ends = list(pool.map(one, zip(names, dirs)))
    for m, e in zip(names, ends):
        p = e["positions"]
        bond = max(abs((p[0][c] - p[1][c]) % 1.0 - 0.25) for c in range(3))
        check(f"methods: {m}", e["converged"] and e["largest_force"] < 1 and bond < 5e-4,
              f"{e['geometries']} geometries, largest force {e['largest_force']:.3f} mRy/bohr, energy {e['energy']:.8f} Ry, bond off by {bond:.1e} of the lattice constant")
    spread = max(e["energy"] for e in ends) - min(e["energy"] for e in ends)
    check("methods: same minimum", spread < 2e-6, f"energies within {spread:.1e} Ry")


for part in parts: {"cycle": cycle, "difference": difference, "methods": methods}[part]()
print("all parts agree" if not failed else f"{len(failed)} differences")
sys.exit(1 if failed else 0)
