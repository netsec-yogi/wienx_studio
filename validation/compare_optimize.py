#!/usr/bin/env python3
"""Volume series and equation of state: WienX against x optimize, x eosfit and run_lapw of WIEN2k.

usage: compare_optimize.py WORKDIR [structs|ratios|grids|eos|surfaces|series|ratio|ortho|plane ...] [-cases si,...] [-keep]

structs  every distinct struct file below wien2k-src: the files of `x optimize` (choice 1) for eight changes
         of the volume against those of `wienx optimize`, byte for byte.
ratios   every distinct struct file below wien2k-src: the files of `x optimize` (choice 2, c/a at constant
         volume) for eight changes against those of `wienx optimize -coa`, byte for byte. WienX refuses
         lattices that are not hexagonal, rhombohedral or tetragonal; the original does not.
eos      200 sets of volumes and energies (Birch-Murnaghan curves of random parameters, 5 to 11 points, with
         and without noise): the Birch-Murnaghan fit of `x eosfit` against `wienx eosfit`. The bulk moduli
         are compared after the conversion constant of the original (14703.6 GPa per Ry/bohr^3) is put in.
series   whole series for the cases named: the original as optimize.job runs it with a starting density
         from dstart for every volume (x dstart; run_lapw), WienX with `calculate -volumes`; volumes,
         energies and the two fits.

ratio    a series of ratios c/a of hcp magnesium (five ratios, 500 k-points, temperature broadening of 0.008 Ry:
         with the tetrahedron method the charge distance of neither code settles below 2e-4): the original (x optimize choice
         2; x dstart; run_lapw) against `calculate -coa`; the polynomial fit against least squares in exact
         arithmetic. Not part of the default (it takes minutes).
grids    every distinct struct file: the files of `x optimize` (choice 8, three volumes at three ratios) against
         those of `wienx optimize -volumes ... -coa ...`, byte for byte.
surfaces 200 sets of energies on grids of a and c (harmonic surfaces of random parameters; exact, with noise,
         with a cubic term): `eosfit6` as `parabolfit_lapw -t 2` runs it against `wienx parabolfit`.
plane    a grid of hcp magnesium, three volumes at three ratios: the original against `calculate -volumes
         -coa`, and the surfaces fitted by eosfit6 and by WienX. Not part of the default (it takes minutes).

-keep    series, ratio, plane: compare the calculations that WORKDIR holds from an earlier run again, without running them.

The original programs optimize and eosfit are compiled into WORKDIR/bin from wien2k-src.
"""
import hashlib, json, pathlib, random, re, subprocess, sys, os, shutil

here = pathlib.Path(__file__).resolve().parent
root = here.parent.parent
wienx = pathlib.Path(os.environ.get("WIENX_BINARY", here.parent / "target/release/wienx"))
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(sys.argv[1]).resolve()
args = sys.argv[2:]
cases = ["si"]
keep = "-keep" in args
if keep: args.remove("-keep")
if "-cases" in args:
    i = args.index("-cases"); cases = args[i + 1].split(","); del args[i:i + 2]
parts = args or ["structs", "ratios", "grids", "eos", "surfaces", "series"]
CHANGES = [-10, -5, -2.5, 0, 3.33, 5, 10, 17.5]
GPA = 14710.5076
bin_ = work / "bin"; bin_.mkdir(parents=True, exist_ok=True)
F = "-ffree-form -O2 -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch -w".split()
for name, sources, libs in (("optimize", ["optimize.f"], []), ("eosfit", ["eosfit.f", "gtfnam.f", "lmdif.f"], []),
                            ("eosfit6", ["eosfit6.f", "gtfnam.f", "all.f", "eigvs.f", "stderr.f"], ["-lopenblas"])):
    if not (bin_ / name).exists():
        subprocess.run(["gfortran", *F, "-o", bin_ / name, *[root / f"wien2k-src/SRC_{name}" / s for s in sources], *libs], check=True, cwd=bin_)

def run(cmd, cwd, stdin="", env=None):
    return subprocess.run(cmd, cwd=cwd, input=stdin, capture_output=True, text=True, env=env)

def structs(choice="1", option="-volumes", tag="vol"):
    files = {}
    for p in sorted((root / "wien2k-src").rglob("*.struct")):
        files.setdefault(hashlib.md5(p.read_bytes()).digest(), p)
    same = different = refused = 0
    counts = {}
    for n, path in enumerate(sorted(files.values())):
        d = work / "structs" / f"{n:03}"
        shutil.rmtree(d, ignore_errors=True)
        for k in ("orig", "rust"):
            (d / k).mkdir(parents=True); (d / k / "c.struct").write_bytes(path.read_bytes())
        (d / "orig/optimize.def").write_text("20,'c_initial.struct','unknown','formatted',0\n15,'optimize.opt','unknown','formatted',0\n16,'optimize.job','unknown','formatted',0\n17,'c.struct','old','formatted',0\n")
        chosen = choice
        if choice == "2":
            # c/a: with b = a (choice 2) where a and b are the same, at the b/a given (choice 3) where they differ
            try:
                line = path.read_text(errors="replace").splitlines()[3]
                a, b = float(line[0:10]), float(line[10:20])
                chosen = "2" if abs(a - b) < 5e-7 * max(abs(a), abs(b)) else "3"
            except (ValueError, IndexError):
                pass
        counts[chosen] = counts.get(chosen, 0)
        o = run([bin_ / "optimize", "optimize.def"], d / "orig", chosen + "\n%d\n%s\n" % (len(CHANGES), "\n".join(str(c) for c in CHANGES)))
        r = run([wienx, "optimize", "c", option, ",".join(str(c) for c in CHANGES)], d / "rust")
        made = sorted(p.name for p in (d / "orig").glob(f"c_{tag}_*.struct"))
        if r.returncode != 0:
            # refused by WienX: the original must not have made usable files either (overflow of the format, no numbers)
            fourth = lambda m: ((d / "orig" / m).read_text(errors="replace").splitlines() + [""] * 4)[3]
            number = lambda x: float(x) if re.fullmatch(r"-?\d*\.?\d+", x) else -1.0
            bad = [m for m in made if "*" not in fourth(m) and len(fourth(m).split()) >= 3 and all(number(x) > 0 for x in fourth(m).split()[:3])]
            refused += 1
            if tag != "vol" and f"-{tag}:" in r.stderr:
                continue  # a lattice whose ratio WienX does not vary
            if bad and o.returncode == 0:
                different += 1; print(f"DIFFERENT {path}: WienX refuses ({r.stderr.strip()[-120:]}), the original writes {len(made)} files")
            continue
        ours = sorted(p.name for p in (d / "rust").glob(f"c_{tag}_*.struct"))
        bad = [m for m in set(made) | set(ours) if not ((d / "orig" / m).exists() and (d / "rust" / m).exists() and (d / "orig" / m).read_bytes() == (d / "rust" / m).read_bytes())]
        template = (d / "orig/c_initial.struct").read_bytes() == (d / "rust/c_initial.struct").read_bytes()
        if bad or not template or len(made) != len(CHANGES):
            different += 1; print(f"DIFFERENT {path}: {sorted(bad)[:3]} template same: {template}; files {len(made)}/{len(ours)}")
        else:
            same += 1; counts[chosen] += 1
    by_choice = "" if tag == "vol" else " (" + ", ".join(f"choice {c}: {n}" for c, n in sorted(counts.items())) + ")"
    print(f"{ {'vol': 'structs', 'coa': 'ratios', 'boa': 'ratios b/a'}[tag]}: {len(files)} distinct struct files, {len(CHANGES)} changes each: {same} the same byte for byte{by_choice}, {different} different, {refused} refused by WienX")
    return different

GRID = ([-5, 0, 6.5], [-3, 0, 4])

def grids():
    """Choice 8 of x optimize: every volume at every ratio."""
    files = {}
    for p in sorted((root / "wien2k-src").rglob("*.struct")):
        files.setdefault(hashlib.md5(p.read_bytes()).digest(), p)
    same = different = refused = 0
    for n, path in enumerate(sorted(files.values())):
        d = work / "grids" / f"{n:03}"
        shutil.rmtree(d, ignore_errors=True)
        for k in ("orig", "rust"):
            (d / k).mkdir(parents=True); (d / k / "c.struct").write_bytes(path.read_bytes())
        (d / "orig/optimize.def").write_text("20,'c_initial.struct','unknown','formatted',0\n15,'optimize.opt','unknown','formatted',0\n16,'optimize.job','unknown','formatted',0\n17,'c.struct','old','formatted',0\n")
        stdin = "8\n" + "".join(f"{len(l)}\n" + "".join(f"{c}\n" for c in l) for l in GRID)
        run([bin_ / "optimize", "optimize.def"], d / "orig", stdin)
        r = run([wienx, "optimize", "c", "-volumes", ",".join(map(str, GRID[0])), "-coa", ",".join(map(str, GRID[1]))], d / "rust")
        if r.returncode != 0:
            refused += 1
            if "-coa:" not in r.stderr and "lattice parameter" not in r.stderr and "do not fit" not in r.stderr:
                different += 1; print(f"DIFFERENT {path}: WienX refuses ({r.stderr.strip()[-160:]})")
            continue
        made, ours = sorted(p.name for p in (d / "orig").glob("c_v+c_*.struct")), sorted(p.name for p in (d / "rust").glob("c_v+c_*.struct"))
        bad = [m for m in set(made) | set(ours) if not ((d / "orig" / m).exists() and (d / "rust" / m).exists() and (d / "orig" / m).read_bytes() == (d / "rust" / m).read_bytes())]
        if bad or len(made) != 9:
            different += 1; print(f"DIFFERENT {path}: {sorted(bad)[:3]}; files {len(made)}/{len(ours)}")
        else:
            same += 1
    print(f"grids: {len(files)} distinct struct files, 3 volumes at 3 ratios each: {same} the same byte for byte, {different} different, {refused} refused by WienX (lattices without a ratio to vary)")
    return different

def original_surface(d):
    (d / "eosfit6.def").write_text("10,'c.ene','old','formatted',0\n11,'c.latparam','old','formatted',0\n12,'c.enefit','unknown','formatted',0\n66,'c.outputeos6','unknown','formatted',0\n")
    o = run([bin_ / "eosfit6", "eosfit6.def"], d, "2\n0 0\n")
    m = re.search(r"Fitparameter are\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", o.stdout)
    sigma = re.search(r"Sigma:\s+(\S+)", o.stdout)
    return ([float(x) for x in m.groups()], float(sigma.group(1))) if m and sigma and "*" not in "".join(m.groups()) else None

def our_surface(d):
    r = run([wienx, "parabolfit", "c"], d)
    m = re.search(r"Fitparameter are\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", r.stdout)
    sigma = re.search(r"Sigma:\s+(\S+)", r.stdout)
    return ([float(x) for x in m.groups()], float(sigma.group(1))) if m and sigma else None

def surfaces():
    """200 sets of energies on grids of a and c: harmonic surfaces of random parameters, exact, with noise and with
    a cubic term; eosfit6 (as parabolfit_lapw -t 2 runs it) against `wienx parabolfit`: the six parameters as
    printed (six decimals) and Sigma. Where the two differ, the sums of squares say which is the minimum."""
    rng = random.Random(20270101)
    agree = total = failed = better = worse = 0; worst = [0.0] * 6
    for n in range(200):
        d = work / "surfaces" / f"{n:03}"
        shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        a0, c0, e0 = rng.uniform(4, 12), rng.uniform(5, 25), -rng.uniform(10, 50000)
        x2, x4 = rng.uniform(0.01, 0.3), rng.uniform(0.005, 0.1)
        x6 = rng.uniform(-0.9, 0.9) * 2 * (x2 * x4) ** 0.5
        na, nc, width = rng.randint(3, 5), rng.randint(3, 5), rng.uniform(0.01, 0.03)
        noise, cubic = rng.choice([0.0, 0.0, 1e-6, 1e-5]), rng.choice([0.0, 0.0, 0.3])
        shift = (rng.uniform(-0.3, 0.3) * width, rng.uniform(-0.3, 0.3) * width)
        ene, lat = [], []
        for i in range(na):
            for j in range(nc):
                a = a0 * (1 + shift[0] - width + 2 * width * i / (na - 1)); c = c0 * (1 + shift[1] - width + 2 * width * j / (nc - 1))
                e = e0 + x2 * (a - a0) ** 2 + x4 * (c - c0) ** 2 + x6 * (a - a0) * (c - c0) + cubic * x2 * (a - a0) ** 3 + rng.uniform(-noise, noise)
                ene.append(f"{e:20.8f}\n"); lat.append(f"{a:12.6f}{c:12.6f}\n")
        (d / "c.ene").write_text("".join(ene)); (d / "c.latparam").write_text("".join(lat))
        o, r = original_surface(d), our_surface(d)
        total += 1
        if o is None or r is None:
            failed += 1; print(f"NO FIT set {n}: original {o}, WienX {r}"); continue
        diff = [abs(x - y) / 1e-6 for x, y in zip(o[0], r[0])]
        if max(diff) <= 1.0001:
            agree += 1; worst = [max(x, y) for x, y in zip(worst, diff)]
        else:
            # the sum of squares of each, from its printed parameters, in exact arithmetic of the printed numbers
            def sigma(x):
                rows = [(float(l.split()[0]), float(l.split()[1]), float(e)) for l, e in zip(lat, ene)]
                return (sum((x[0] + x[1] * (a - x[2]) ** 2 + x[3] * (c - x[4]) ** 2 + x[5] * (a - x[2]) * (c - x[4]) - e) ** 2 for a, c, e in rows) / (len(rows) - 1)) ** 0.5
            if r[1] <= o[1] + 1e-8: better += 1
            else: worse += 1
            print(f"set {n} ({na}x{nc} points, noise {noise}, cubic {cubic}): original {o[0]} Sigma {o[1]:.8f}; WienX {r[0]} Sigma {r[1]:.8f}")
    print(f"surfaces: {total} sets, {agree} agree with eosfit6 in every printed digit of the six parameters (one unit of the sixth decimal allowed; largest differences in those units: {', '.join(f'{w:.1f}' for w in worst)}), "
          f"{better} where eosfit6 ended at a larger or equal Sigma than WienX, {worse} where WienX has the larger Sigma, {failed} without a fit")
    return worse + failed

def plane():
    """A grid of hcp magnesium, three volumes at three ratios: the original (x optimize choice 8; x dstart; run_lapw
    for every file; parabolfit_lapw -t 2 as its lines do it, eosfit6) against `calculate -volumes -coa`."""
    case, grid = "mg", ([-4, 0, 4], [-4, 0, 4])
    env = dict(os.environ, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", EDITOR="cat", OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4", RAYON_NUM_THREADS="4", OMP_STACKSIZE="256M", SCRATCH="./")
    d = work / "plane" / case
    o, r = d / "orig" / case, d / "rust" / case
    kept = keep and (d / "rust/events.jsonl").exists()
    if not kept:
        shutil.rmtree(d, ignore_errors=True)
        for k in ("orig", "rust"):
            (d / k / case).mkdir(parents=True); (d / k / case / f"{case}.struct").write_text(MG)
    (o / "optimize.def").write_text(f"20,'{case}_initial.struct','unknown','formatted',0\n15,'optimize.opt','unknown','formatted',0\n16,'optimize.job','unknown','formatted',0\n17,'{case}.struct','old','formatted',0\n")
    name = lambda v, c: ("%s_v+c_%7.2f%7.2f" % (case, v, c)).replace(" ", "_")
    names = [name(v, c) for v in grid[0] for c in grid[1]]
    stdin = "8\\n" + "".join(f"{len(l)}\\n" + "".join(f"{c}\\n" for c in l) for l in grid)
    script = (f"ulimit -s unlimited; init_lapw -b -numk 500 -fermit 0.008 > init.log 2>&1 || exit 1\n"
              f"printf '{stdin}' | {bin_}/optimize optimize.def > optimize.log 2>&1 || exit 3\n"
              f"for i in {' '.join(names)}; do cp $i.struct {case}.struct; rm -f {case}.scf {case}.broyd*; x dstart > /dev/null 2>&1; "
              f"run_lapw -ec 0.000001 -cc 0.0001 > run_$i.log 2>&1 || exit 2; cp {case}.scf $i.scf; done\n")
    first = subprocess.Popen(["bash", "-c", "true" if kept else script], cwd=o, env=env)
    ours = run(["true"] if kept else [wienx, "calculate", case, "-events", "../events.jsonl", "-volumes", ",".join(map(str, grid[0])), "-coa", ",".join(map(str, grid[1])), "-refine", "1",
                "-init", "-numk", "500", "-fermit", "0.008", "-scf", "-ec", "0.000001", "-cc", "0.0001"], r, env=env)
    if first.wait() != 0 or ours.returncode != 0:
        print(f"plane {case}: original exit {first.returncode}, WienX exit {ours.returncode} {ours.stderr.strip()[-300:]}"); return 1
    last = lambda path, label: [l for l in path.read_text().splitlines() if l.startswith(label)][-1]
    fourth = lambda path: path.read_bytes().split(b"\n")[3]
    rows = [(n, float(last(o / f"{n}.scf", ":ENE").split()[-1]), float(last(r / f"{n}.scf", ":ENE").split()[-1]), fourth(o / f"{n}.struct") == fourth(r / f"{n}.struct")) for n in names]
    de = max(abs(eo - er) for _, eo, er, _ in rows); same = all(row[3] for row in rows)
    events = [json.loads(l) for l in (d / "rust/events.jsonl").read_text().splitlines()]
    points = [e for e in events if e["event"] == "volume" and e["state"] == "finished"]
    assert all(e["vary"] == "both" for e in points) and [e["energy"] for e in points[:9]] == [er for _, _, er, _ in rows]
    print(f"plane {case}: {len(rows)} points; lattice parameters of the struct files the same: {same}; largest difference of :ENE {de:.1e} Ry (cycles converged to 1e-6 Ry)")
    for n, eo, er, _ in rows: print(f"   {n}  E {eo:.8f} / {er:.8f}   {er - eo:+.1e}")
    # the fit of the original on its own energies, with the lattice parameters as parabolfit_lapw cuts them from :LAT
    f = d / "fit_orig"; shutil.rmtree(f, ignore_errors=True); f.mkdir()
    (f / "c.ene").write_text("".join(last(o / f"{n}.scf", ":ENE").split("=")[1] + "\n" for n in names))
    (f / "c.latparam").write_text("".join(last(o / f"{n}.scf", ":LAT").split("=")[1][9:] + "\n" for n in names))
    fo = original_surface(f)
    # the same input through WienX, and what the series itself recorded (lattice parameters with six decimals, from the struct files)
    g = d / "fit_rust"; shutil.rmtree(g, ignore_errors=True); g.mkdir()
    for k in ("c.ene", "c.latparam"): shutil.copy(f / k, g / k)
    fr = our_surface(g)
    fits = [e for e in events if e["event"] == "surface"]
    s0, s1 = fits[0], fits[-1]
    print(f"   eosfit6 on the energies of the original:       E {fo[0][0]:.6f}  a {fo[0][2]:.6f}  c {fo[0][4]:.6f}  x2 {fo[0][1]:.6f}  x4 {fo[0][3]:.6f}  x6 {fo[0][5]:.6f}  Sigma {fo[1]:.8f}")
    print(f"   wienx parabolfit on the same input:            E {fr[0][0]:.6f}  a {fr[0][2]:.6f}  c {fr[0][4]:.6f}  x2 {fr[0][1]:.6f}  x4 {fr[0][3]:.6f}  x6 {fr[0][5]:.6f}  Sigma {fr[1]:.8f}")
    print(f"   the series of WienX (struct-file lattice):     E {s0['energy']:.6f}  a {s0['lattice'][0]:.6f}  c {s0['lattice'][2]:.6f}  x2 {s0['curvatures'][0]:.6f}  x4 {s0['curvatures'][1]:.6f}  x6 {s0['curvatures'][2]:.6f}  Sigma {s0['sigma']:.8f}")
    print(f"   minimum of the series: V {s0['volume']:.4f} bohr^3 ({s0['change_percent']:+.3f} %), c/a {s0['ratio']:.6f} ({s0['ratio_change_percent']:+.3f} %), bracketed {s0['bracketed']}")
    refined = points[9:]
    if refined: print(f"   refinement calculated at {refined[0]['change_percent']:+.2f} % / {refined[0]['ratio_change_percent']:+.2f} %: E {refined[0]['energy']:.8f} Ry, the surface gave {s0['energy']:.8f}; after it: a {s1['lattice'][0]:.6f} c {s1['lattice'][2]:.6f} settled {s1['settled']}")
    fit_same = max(abs(x - y) for x, y in zip(fo[0], fr[0])) <= 2e-6
    near = abs(s0["lattice"][0] - fo[0][2]) < 2e-4 and abs(s0["lattice"][2] - fo[0][4]) < 5e-4
    return int(not (same and de < 5e-6 and fit_same and near))

def original_fit(d):
    (d / "eosfit.def").write_text("20,'c.struct','old','formatted',0\n55,'c.vol','old','formatted',0\n66,'c.outputeos','unknown','formatted',0\n9,'c.eosfit','unknown','formatted',0\n11,'c.eosfitb','unknown','formatted',0\n13,'c.eosfitv','unknown','formatted',0\n15,'c.eosfitp','unknown','formatted',0\n")
    run([bin_ / "eosfit", "eosfit.def"], d, "Y\n0\n")
    text = (d / "c.outputeos").read_text() if (d / "c.outputeos").exists() else ""
    m = re.search(r"Birch-Murnaghan\s+info.*?V0,B\(GPa\),BP,E0\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", text, re.S)
    return [float(x) for x in m.groups()] if m and "*" not in "".join(m.groups()) else None

def our_fit(d):
    r = run([wienx, "eosfit", "c"], d)
    m = re.search(r"V0 \(bohr\*\*3\), B \(GPa\), BP, E0 \(Ry\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", r.stdout)
    return [float(x) for x in m.groups()] if m else None

def energy(v, v0, b, bp, e0):
    eta2 = (v0 / v) ** (2 / 3)
    return e0 + 9 / 16 * b / GPA * v0 * ((eta2 - 1) ** 3 * bp + (eta2 - 1) ** 2 * (6 - 4 * eta2))

def exact_fit(path):
    """The least-squares minimum itself, in arithmetic of 80 digits: the Birch-Murnaghan form of third order is
    a cubic polynomial in V**(-2/3). Returns V0, B (GPa, with the constant of WienX), B', E0."""
    from decimal import Decimal as D, getcontext
    getcontext().prec = 80
    pts = [tuple(map(D, l.split())) for l in path.read_text().splitlines() if l.strip()]
    x = [v ** (D(-2) / 3) for v, _ in pts]
    a = [[sum(xi ** (i + j) for xi in x) for j in range(4)] + [sum(xi ** i * e for xi, (_, e) in zip(x, pts))] for i in range(4)]
    for c in range(4):
        p = max(range(c, 4), key=lambda r: abs(a[r][c])); a[c], a[p] = a[p], a[c]
        for r in range(4):
            if r != c:
                f = a[r][c] / a[c][c]; a[r] = [u - f * w for u, w in zip(a[r], a[c])]
    c = [a[i][4] / a[i][i] for i in range(4)]
    x0 = (-c[2] + (c[2] ** 2 - 3 * c[3] * c[1]).sqrt()) / (3 * c[3])
    v0 = x0 ** (D(-3) / 2)
    d2, d3 = (2 * c[2] + 6 * c[3] * x0) * x0 * x0, 6 * c[3] * x0 ** 3
    return [float(v0), float(D(4) / 9 * d2 / v0 * D(str(GPA))), float(4 + D(2) / 3 * d3 / d2), float(c[0] + c[1] * x0 + c[2] * x0 ** 2 + c[3] * x0 ** 3)]

def compare_fits(o, r):
    """Differences in units of the last printed digit (4 decimals; E0: 6), B with the constant of the original."""
    r = [r[0], r[1] * 14703.6 / GPA, r[2], r[3]]
    return [abs(a - b) / u for a, b, u in zip(o, r, (1e-4, 1e-4, 1e-4, 1e-6))]

def eos():
    rng = random.Random(20261228)
    worst = [0.0] * 4; agree = total = failed = wrong = original_short = 0; worst_exact = [0.0] * 4
    for n in range(200):
        d = work / "eos" / f"{n:03}"
        shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        v0, b, bp, e0 = rng.uniform(50, 3000), rng.uniform(5, 400), rng.uniform(2.5, 6.5), -rng.uniform(10, 50000)
        points, width, noise = rng.randint(5, 11), rng.uniform(4, 12), rng.choice([0.0, 0.0, 1e-6, 1e-5])
        centre = rng.uniform(-0.3, 0.3) * width
        lines = []
        for k in range(points):
            v = v0 * (1 + (centre - width + 2 * width * k / (points - 1)) / 100)
            lines.append(f"{v:14.4f} {energy(v, v0, b, bp, e0) + rng.uniform(-noise, noise):18.8f}\n")
        (d / "c.vol").write_text("".join(lines))
        (d / "c.struct").write_text("title\nP   LATTICE,NONEQUIV.ATOMS:  1\nMODE OF CALC=RELA unit=bohr\n 10.000000 10.000000 10.000000 90.000000 90.000000 90.000000\n")
        o, r = original_fit(d), our_fit(d)
        total += 1
        if o is None or r is None:
            failed += 1; print(f"NO FIT set {n}: original {o}, WienX {r}"); continue
        diff = compare_fits(o, r)
        worst = [max(a, b) for a, b in zip(worst, diff)]
        # WienX against the minimum itself: half a unit of the last printed place, and a little for the print
        x = exact_fit(d / "c.vol")
        off = [abs(a - b) / u for a, b, u in zip(x, r, (1e-4, 1e-4, 1e-4, 1e-6))]
        worst_exact = [max(a, b) for a, b in zip(worst_exact, off)]
        if max(off) > 0.5001:
            wrong += 1; print(f"WRONG set {n}: WienX {r}, the minimum is {x}")
        if max(diff) <= 1.0001: agree += 1
        else:
            original_short += 1
            print(f"set {n} ({points} points, noise {noise}): original {o}  WienX {r}  the minimum in 80 digits: V0 {x[0]:.6f} B {x[1] * 14703.6 / GPA:.6f} (constant of the original) B' {x[2]:.6f}")
    print(f"eos: {total} sets, {agree} agree with x eosfit in every printed digit (V0, B, B' to 1e-4, E0 to 1e-6 Ry; one unit of the last place allowed), {original_short} where x eosfit stopped short of the minimum, {failed} without a fit; largest differences in units of the last place: V0 {worst[0]:.1f}, B {worst[1]:.1f}, B' {worst[2]:.1f}, E0 {worst[3]:.1f}")
    print(f"eos: WienX against the least-squares minimum in 80-digit arithmetic: {total - failed - wrong} of {total - failed} within half a unit of the last printed place (largest: V0 {worst_exact[0]:.2f}, B {worst_exact[1]:.2f}, B' {worst_exact[2]:.2f}, E0 {worst_exact[3]:.2f})")
    return wrong + failed

def series():
    changes = [-6, -3, 0, 3, 6]
    env = dict(os.environ, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", EDITOR="cat", OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", RAYON_NUM_THREADS="2", OMP_STACKSIZE="256M")
    bad = 0
    for case in cases:
        source = next(p for p in [here / f"reference/{case}/{case}.struct", *sorted((root / "wien2k-src").rglob(f"{case}.struct"))] if p.exists())
        d = work / "series" / case
        o, r = d / "orig" / case, d / "rust" / case
        kept = keep and (d / "rust/events.jsonl").exists()
        if not kept:
            shutil.rmtree(d, ignore_errors=True)
            for k in ("orig", "rust"):
                (d / k / case).mkdir(parents=True); (d / k / case / f"{case}.struct").write_bytes(source.read_bytes())
        env["SCRATCH"] = "./"
        (o / "optimize.def").write_text(f"20,'{case}_initial.struct','unknown','formatted',0\n15,'optimize.opt','unknown','formatted',0\n16,'optimize.job','unknown','formatted',0\n17,'{case}.struct','old','formatted',0\n")
        names = " ".join(("%s_vol_%7.2f" % (case, c)).replace(" ", "_") for c in changes)
        script = (f"ulimit -s unlimited; init_lapw -b -numk 200 > init.log 2>&1 || exit 1\n"
                  f"printf '1\\n{len(changes)}\\n" + "".join(f"{c}\\n" for c in changes) + f"' | {bin_}/optimize optimize.def > optimize.log 2>&1 || exit 3\n"
                  f"for i in {names}; do cp $i.struct {case}.struct; rm -f {case}.scf {case}.broyd*; x dstart > /dev/null 2>&1; "
                  f"run_lapw -ec 0.000001 -cc 0.0001 > run_$i.log 2>&1 || exit 2; cp {case}.scf $i.scf; done\n")
        first = subprocess.Popen(["bash", "-c", "true" if kept else script], cwd=o, env=env)
        ours = run(["true"] if kept else [wienx, "calculate", case, "-events", "../events.jsonl", "-volumes", ",".join(str(c) for c in changes), "-refine", "0",
                    "-init", "-numk", "200", "-scf", "-ec", "0.000001", "-cc", "0.0001"], r, env=env)
        if first.wait() != 0 or ours.returncode != 0:
            bad += 1; print(f"series {case}: original exit {first.returncode}, WienX exit {ours.returncode} {ours.stderr.strip()[-300:]}"); continue
        last = lambda path, label: float([l for l in path.read_text().splitlines() if l.startswith(label)][-1].split()[-1])
        rows = []
        for c in changes:
            name = ("%s_vol_%7.2f" % (case, c)).replace(" ", "_")
            same_struct = (o / f"{name}.struct").read_bytes() == (r / f"{name}.struct").read_bytes()
            rows.append((c, last(o / f"{name}.scf", ":VOL"), last(o / f"{name}.scf", ":ENE"), last(r / f"{name}.scf", ":VOL"), last(r / f"{name}.scf", ":ENE"), same_struct))
        events = [json.loads(l) for l in (d / "rust/events.jsonl").read_text().splitlines()]
        recorded = [(e["change_percent"], e["volume"], e["energy"]) for e in events if e["event"] == "volume" and e["state"] == "finished"]
        assert recorded == [(float(c), vr, er) for c, _, _, vr, er, _ in rows], (recorded, rows)
        de = max(abs(eo - er) for _, _, eo, _, er, _ in rows)
        dv = max(abs(vo - vr) for _, vo, _, vr, _, _ in rows)
        (o / "c.vol").write_text("".join(f"{vo:14.5f} {eo:18.8f}\n" for _, vo, eo, _, _, _ in rows)); (o / "c.struct").write_bytes(source.read_bytes())
        fo = original_fit(o)
        (r / "c.vol").write_text("".join(f"{vr:14.5f} {er:18.8f}\n" for _, _, _, vr, er, _ in rows)); fr = our_fit(r)
        if not kept: assert (r / f"{case}.vol").read_text() == (r / "c.vol").read_text(), "case.vol is not the volumes and energies of the series"
        eos_event = [e for e in events if e["event"] == "eos"][-1]
        assert abs(eos_event["volume"] - fr[0]) < 1e-4 and abs(eos_event["bulk_modulus_gpa"] - fr[1]) < 1e-4, (eos_event, fr)
        structs_same = all(row[5] for row in rows)
        ok = structs_same and dv < 1e-5 and de < 5e-6
        bad += not ok
        print(f"series {case}: {len(rows)} volumes; struct files the same: {structs_same}; largest difference of :VOL {dv:.1e} bohr^3, of :ENE {de:.1e} Ry (cycles converged to 1e-6 Ry)")
        for c, vo, eo, vr, er, _ in rows: print(f"   {c:6.2f} %  V {vo:.5f} / {vr:.5f}   E {eo:.8f} / {er:.8f}   {er - eo:+.1e}")
        print(f"   fit of the original energies by x eosfit:  V0 {fo[0]:.4f}  B {fo[1]:.4f} GPa  B' {fo[2]:.4f}  E0 {fo[3]:.6f}")
        print(f"   fit of the WienX energies by wienx eosfit: V0 {fr[0]:.4f}  B {fr[1]:.4f} GPa ({fr[1] * 14703.6 / GPA:.4f} with the constant of the original)  B' {fr[2]:.4f}  E0 {fr[3]:.6f}")
    return bad

MG = """mg_hcp
H   LATTICE,NONEQUIV.ATOMS:  1
MODE OF CALC=RELA unit=bohr
  6.064900  6.064900  9.846400 90.000000 90.000000120.000000
ATOM  -1: X=0.33333333 Y=0.66666667 Z=0.25000000
          MULT= 2          ISPLIT= 4
      -1: X=0.66666667 Y=0.33333333 Z=0.75000000
Mg         NPT=  781  R0=0.00010000 RMT=    2.6000   Z: 12.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   0      NUMBER OF SYMMETRY OPERATIONS
"""

def exact_polynomial(xs, es, degree):
    """Least squares in exact arithmetic: the coefficients of the powers of x, from the constant on."""
    from fractions import Fraction as Fr
    xs, es, n = [Fr(repr(x)) for x in xs], [Fr(repr(e)) for e in es], degree + 1
    a = [[sum(x ** (i + j) for x in xs) for j in range(n)] + [sum(x ** i * e for x, e in zip(xs, es))] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if a[r][col] != 0); a[col], a[piv] = a[piv], a[col]
        for r in range(n):
            if r != col:
                f = a[r][col] / a[col][col]; a[r] = [u - f * v for u, v in zip(a[r], a[col])]
    return [float(a[i][n] / a[i][i]) for i in range(n)]

# hcp magnesium in its orthohexagonal cell (C-centred, a, b = sqrt(3) a, c; the atom at 0, 1/3, 1/4) with b made
# 2 per cent longer: a and b differ, so c/a is varied at the b/a given and b/a at the c/a given. The cell is
# hexagonal again at b/a smaller by 1 - 1/1.02 = 1.96 per cent, which is where the energy has to be lowest.
MGO = """mg_orthohexagonal_b_2_per_cent_longer
CXY LATTICE,NONEQUIV.ATOMS:  1
MODE OF CALC=RELA unit=bohr
  6.064900 10.714796  9.846400 90.000000 90.000000 90.000000
ATOM  -1: X=0.00000000 Y=0.33333333 Z=0.25000000
          MULT= 2          ISPLIT= 8
      -1: X=0.00000000 Y=0.66666667 Z=0.75000000
Mg         NPT=  781  R0=0.00010000 RMT=    2.6000   Z: 12.0
LOCAL ROT MATRIX:    1.0000000 0.0000000 0.0000000
                     0.0000000 1.0000000 0.0000000
                     0.0000000 0.0000000 1.0000000
   0      NUMBER OF SYMMETRY OPERATIONS
"""

def ortho():
    """c/a at the b/a given and b/a at the c/a given (choices 3 and 4 of x optimize) for a cell with a and b
    different, each series against the original."""
    return ratio("mgo", MGO, "3", "-coa", "coa", [-4, -2, 0, 2, 4], "c/a") + ratio("mgo", MGO, "4", "-boa", "boa", [-4, -2, 0, 2, 4], "b/a", expected=-100 * (1 - 1 / 1.02))

def ratio(case="mg", text=None, choice="2", option="-coa", tag="coa", changes=(-6, -3, 0, 3, 6), label="c/a", expected=None):
    """A series of ratios of hcp magnesium: the original (x optimize choice 2, 3 or 4, dstart and run_lapw for
    every file) against `wienx calculate -coa` or `-boa`; then the fit of WienX against least squares in exact
    arithmetic."""
    text, changes = text or MG, list(changes)
    env = dict(os.environ, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", EDITOR="cat", OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4", RAYON_NUM_THREADS="4", OMP_STACKSIZE="256M", SCRATCH="./")
    d = work / ("ratio" if choice == "2" else f"ratio{choice}") / case
    o, r = d / "orig" / case, d / "rust" / case
    kept = keep and (d / "rust/events.jsonl").exists()
    if not kept:
        shutil.rmtree(d, ignore_errors=True)
        for k in ("orig", "rust"):
            (d / k / case).mkdir(parents=True); (d / k / case / f"{case}.struct").write_text(text)
    (o / "optimize.def").write_text(f"20,'{case}_initial.struct','unknown','formatted',0\n15,'optimize.opt','unknown','formatted',0\n16,'optimize.job','unknown','formatted',0\n17,'{case}.struct','old','formatted',0\n")
    name = lambda c: ("%s_%s_%7.2f" % (case, tag, c)).replace(" ", "_")
    script = (f"ulimit -s unlimited; init_lapw -b -numk 500 -fermit 0.008 > init.log 2>&1 || exit 1\n"
              f"printf '{choice}\\n{len(changes)}\\n" + "".join(f"{c}\\n" for c in changes) + f"' | {bin_}/optimize optimize.def > optimize.log 2>&1 || exit 3\n"
              f"for i in {' '.join(name(c) for c in changes)}; do cp $i.struct {case}.struct; rm -f {case}.scf {case}.broyd*; x dstart > /dev/null 2>&1; "
              f"run_lapw -ec 0.000001 -cc 0.0001 > run_$i.log 2>&1 || exit 2; cp {case}.scf $i.scf; done\n")
    first = subprocess.Popen(["bash", "-c", "true" if kept else script], cwd=o, env=env)
    ours = run(["true"] if kept else [wienx, "calculate", case, "-events", "../events.jsonl", option, ",".join(str(c) for c in changes), "-refine", "1",
                "-init", "-numk", "500", "-fermit", "0.008", "-scf", "-ec", "0.000001", "-cc", "0.0001"], r, env=env)
    if first.wait() != 0 or ours.returncode != 0:
        print(f"ratio {case}: original exit {first.returncode}, WienX exit {ours.returncode} {ours.stderr.strip()[-300:]}"); return 1
    last = lambda path, label: float([l for l in path.read_text().splitlines() if l.startswith(label)][-1].split()[-1])
    # the templates of the two differ where the symmetry programs write a zero with and without sign (the
    # initialisation, not this step): the lattice parameters are compared, and the rest with each template
    fourth = lambda path: path.read_bytes().split(b"\n")[3]
    rest = lambda path: [l for n, l in enumerate(path.read_bytes().split(b"\n")) if n != 3]
    rows = [(c, last(o / f"{name(c)}.scf", ":ENE"), last(r / f"{name(c)}.scf", ":ENE"), last(o / f"{name(c)}.scf", ":VOL"), last(r / f"{name(c)}.scf", ":VOL"),
             fourth(o / f"{name(c)}.struct") == fourth(r / f"{name(c)}.struct") and all(rest(k / f"{name(c)}.struct") == rest(k / f"{case}_initial.struct") for k in (o, r))) for c in changes]
    events = [json.loads(l) for l in (d / "rust/events.jsonl").read_text().splitlines()]
    points = [e for e in events if e["event"] == "volume" and e["state"] == "finished"]
    assert all(e["vary"] == "ratio" and e["axis"] == label for e in points)
    assert [(e["change_percent"], e["energy"]) for e in points[:len(changes)]] == [(float(c), er) for c, _, er, _, _, _ in rows], (points, rows)
    de = max(abs(eo - er) for _, eo, er, _, _, _ in rows); dv = max(abs(vo - vr) for _, _, _, vo, vr, _ in rows)
    same = all(row[5] for row in rows)
    print(f"ratio {label} {case} (choice {choice}): {len(rows)} ratios; lattice parameters of the struct files the same, the rest that of each template: {same}; largest difference of :VOL {dv:.1e} bohr^3, of :ENE {de:.1e} Ry (cycles converged to 1e-6 Ry)")
    for c, eo, er, vo, vr, _ in rows: print(f"   {c:6.2f} %  V {vo:.5f} / {vr:.5f}   E {eo:.8f} / {er:.8f}   {er - eo:+.1e}")
    # the fits recorded: the first after the series, the last with the refinement
    bad = not (same and dv < 1e-4 and de < 5e-6)
    fits = [e for e in events if e["event"] == "shape"]
    for fit in (fits[0], fits[-1]):
        xs, es = [p["change_percent"] for p in fit["points"]], [p["energy"] for p in fit["points"]]
        exact = exact_polynomial(xs, es, fit["degree"])
        value = lambda coefficients, x: sum(c * x ** k for k, c in enumerate(coefficients))
        off = max(abs(value(exact, x) - value(fit["coefficients"], x)) for x in [min(xs) + (max(xs) - min(xs)) * n / 50 for n in range(51)])
        curve = max(abs(value(exact, x) - e) for x, e in fit["curve"])
        # the minimum of the exact polynomial near the one recorded, by bisection of its slope
        slope = lambda x: sum(k * c * x ** (k - 1) for k, c in enumerate(exact) if k)
        lo, hi = fit["change_percent"] - 0.5, fit["change_percent"] + 0.5
        for _ in range(100):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if slope(mid) < 0 else (lo, mid)
        print(f"   fit of degree {fit['degree']} to {len(xs)} points: minimum at {fit['change_percent']:+.4f} % ({label} {fit['ratio']:.6f}), exact least squares {lo:+.4f} %; "
              f"curves differ by at most {max(off, curve):.1e} Ry; settled: {fit['settled']}; a, b, c at the minimum {fit['lattice'][0]:.6f}, {fit['lattice'][1]:.6f}, {fit['lattice'][2]:.6f} bohr, {fit['constant']} kept")
        bad = bad or abs(lo - fit["change_percent"]) > 1e-4 or max(off, curve) > 1e-9
    refined = points[len(changes):]
    if refined: print(f"   refinement calculated at {refined[0]['change_percent']:+.2f} %: E {refined[0]['energy']:.8f} Ry, the fit before gave {fits[0]['energy']:.8f}")
    if expected is not None:
        found = fits[-1]["change_percent"]
        print(f"   the cell is hexagonal again at {expected:+.3f} %: the minimum of the fit is at {found:+.3f} %")
        bad = bad or abs(found - expected) > 0.15
    return int(bad)

failures = sum({"structs": structs, "ratios": lambda: structs("2", "-coa", "coa") + structs("4", "-boa", "boa"), "eos": eos, "series": series, "ratio": ratio, "ortho": ortho, "grids": grids, "surfaces": surfaces, "plane": plane}[p]() for p in parts)
sys.exit(1 if failures else 0)
