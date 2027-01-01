#!/usr/bin/env python3
"""Forces in the cycle and the optimization of positions: WienX against run_lapw -fc of WIEN2k and against
energy differences.

usage: compare_relax.py WORKDIR [cycle|difference|methods|polar ...]

cycle       `wienx scf -fc` and `run_lapw -fc` of the original from the same initialisation (wienx init):
            number of iterations, total energy and the lines :FOR, :FGL and :FCHECK of the last iteration.
difference  the force against the energy: the silicon atom of a distorted SiGe cell is moved by +-0.002 of
            the lattice constant along (111); the difference of the two total energies against the force
            at the middle times the distance (central difference; the third-order term is below 1e-4 of it).
methods     `wienx calculate -positions` with bfgs, lbfgs and cg on a cell with six free coordinates: all
            three have to reach forces below the threshold at the same bond (a quarter of the diagonal).
polar       wurtzite ZnO, where all atoms may slide together along the axis and the calculated forces do not
            sum to zero: the optimization with no atom held (the mean force taken off) against the one with
            zinc held; both have to converge to the same energy and the same distance between the layers,
            and the crystal must not move as a whole.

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
parts = argv[2:] or ["cycle", "difference", "methods", "polar"]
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


def polar():
    # wurtzite ZnO with c/a 4 per cent above that of compare_berry.py, where an optimization without a held
    # atom used to push the crystal along its axis until the geometries ran out
    berry = (here / "compare_berry.py").read_text()
    zno = re.search(r'^ZNO = """(.*?)"""', berry, re.S | re.M).group(1)
    names = ["polar_free", "polar_held"]
    for name in names:
        d = work / name / "case"
        shutil.rmtree(work / name, ignore_errors=True); d.mkdir(parents=True)
        (d / "c.struct").write_text(zno)
        run(d, "optimize", "c", "-coa", "4")
        shutil.copy(d / "c_coa____4.00.struct", d / "case.struct")

    def one(name):
        d = work / name / "case"
        held = ["-fix", "1"] if name == "polar_held" else []
        out = subprocess.run([wienx, "calculate", "case", "-events", "../events.jsonl", "-positions", "bfgs", "-fmax", "0.2", *held, "-init", "-numk", "200",
                              "-scf", "-ec", "0.000001", "-cc", "0.0001"], cwd=d, env=dict(env, OMP_NUM_THREADS="4"), capture_output=True, text=True)
        events = [json.loads(l) for l in (d.parent / "events.jsonl").read_text().splitlines()]
        return out.returncode, [e for e in events if e["event"] == "relaxation"][-1], [e for e in events if e["event"] == "geometry" and e["state"] == "finished"]
    with ThreadPoolExecutor(2) as pool: (code_f, free, steps_f), (code_h, held, steps_h) = list(pool.map(one, names))
    u = lambda e: (e["positions"][2][2] - e["positions"][0][2]) % 1.0
    net = free["net_force"]
    check("polar: no atom held", code_f == 0 and free["converged"] and free["geometries"] <= 10 and free["largest_force"] < 0.2,
          f"{free['geometries']} geometries, largest force less the mean {free['largest_force']:.3f} mRy/bohr, mean force not followed {net[2]:.3f} along the axis "
          f"({abs(net[0]) + abs(net[1]):.1e} across), energy {free['energy']:.8f} Ry")
    size = sum(x * x for x in net) ** 0.5
    table = work / "polar_free/case/case.outputmin"
    check("polar: the mean force is larger than the threshold, and that is said",
          abs(free["net_force_size"] - size) < 1e-12 and free["net_force_large"] == (size > 0.2) and held["net_force_large"] is None
          and ("WARNING: this mean force" in table.read_text()) == (size > 0.2),
          f"mean force {size:.3f} mRy/bohr against a threshold of 0.2: net_force_large {free['net_force_large']}")
    check("polar: zinc held", code_h == 0 and held["converged"] and held["net_force"] is None,
          f"{held['geometries']} geometries, largest force {held['largest_force']:.3f} mRy/bohr, energy {held['energy']:.8f} Ry")
    check("polar: same minimum", abs(free["energy"] - held["energy"]) < 1e-6 and abs(u(free) - u(held)) < 2e-4,
          f"energies within {abs(free['energy'] - held['energy']):.1e} Ry, distance of the layers along c {u(free):.5f} and {u(held):.5f}")
    # the energy never rises by more than the convergence of the cycles while the atoms slide
    rises = max((b["energy"] - a["energy"] for a, b in zip(steps_f, steps_f[1:])), default=0.0)
    centre = lambda e: e["positions"][0][2] + e["positions"][1][2]
    drift = abs(centre(steps_f[-1]) - centre(steps_f[0]))
    check("polar: the crystal stays where it is", rises < 2e-6 and drift < 1e-9, f"largest rise of the energy between geometries {rises:.1e} Ry, centre of the first atoms moved by {drift:.1e} of c")


for part in parts: {"cycle": cycle, "difference": difference, "methods": methods, "polar": polar}[part]()
print("all parts agree" if not failed else f"{len(failed)} differences")
sys.exit(1 if failed else 0)
