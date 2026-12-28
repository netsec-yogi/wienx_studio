#!/usr/bin/env python3
"""Volume series and equation of state: WienX against x optimize, x eosfit and run_lapw of WIEN2k.

usage: compare_optimize.py WORKDIR [structs|eos|series ...] [-cases si,...] [-keep]

structs  every distinct struct file below wien2k-src: the files of `x optimize` (choice 1) for eight changes
         of the volume against those of `wienx optimize`, byte for byte.
eos      200 sets of volumes and energies (Birch-Murnaghan curves of random parameters, 5 to 11 points, with
         and without noise): the Birch-Murnaghan fit of `x eosfit` against `wienx eosfit`. The bulk moduli
         are compared after the conversion constant of the original (14703.6 GPa per Ry/bohr^3) is put in.
series   whole series for the cases named: the original as optimize.job runs it with a starting density
         from dstart for every volume (x dstart; run_lapw), WienX with `calculate -volumes`; volumes,
         energies and the two fits.

-keep    series: compare the calculations that WORKDIR holds from an earlier run again, without running them.

The original programs optimize and eosfit are compiled into WORKDIR/bin from wien2k-src.
"""
import hashlib, json, pathlib, random, re, subprocess, sys, os, shutil

here = pathlib.Path(__file__).resolve().parent
root = here.parent.parent
wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(sys.argv[1]).resolve()
args = sys.argv[2:]
cases = ["si"]
keep = "-keep" in args
if keep: args.remove("-keep")
if "-cases" in args:
    i = args.index("-cases"); cases = args[i + 1].split(","); del args[i:i + 2]
parts = args or ["structs", "eos", "series"]
CHANGES = [-10, -5, -2.5, 0, 3.33, 5, 10, 17.5]
GPA = 14710.5076
bin_ = work / "bin"; bin_.mkdir(parents=True, exist_ok=True)
F = "-ffree-form -O2 -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch -w".split()
for name, sources in (("optimize", ["optimize.f"]), ("eosfit", ["eosfit.f", "gtfnam.f", "lmdif.f"])):
    if not (bin_ / name).exists():
        subprocess.run(["gfortran", *F, "-o", bin_ / name, *[root / f"wien2k-src/SRC_{name}" / s for s in sources]], check=True, cwd=bin_)

def run(cmd, cwd, stdin="", env=None):
    return subprocess.run(cmd, cwd=cwd, input=stdin, capture_output=True, text=True, env=env)

def structs():
    files = {}
    for p in sorted((root / "wien2k-src").rglob("*.struct")):
        files.setdefault(hashlib.md5(p.read_bytes()).digest(), p)
    same = different = refused = 0
    for n, path in enumerate(sorted(files.values())):
        d = work / "structs" / f"{n:03}"
        shutil.rmtree(d, ignore_errors=True)
        for k in ("orig", "rust"):
            (d / k).mkdir(parents=True); (d / k / "c.struct").write_bytes(path.read_bytes())
        (d / "orig/optimize.def").write_text("20,'c_initial.struct','unknown','formatted',0\n15,'optimize.opt','unknown','formatted',0\n16,'optimize.job','unknown','formatted',0\n17,'c.struct','old','formatted',0\n")
        o = run([bin_ / "optimize", "optimize.def"], d / "orig", "1\n%d\n%s\n" % (len(CHANGES), "\n".join(str(c) for c in CHANGES)))
        r = run([wienx, "optimize", "c", "-volumes", ",".join(str(c) for c in CHANGES)], d / "rust")
        made = sorted(p.name for p in (d / "orig").glob("c_vol_*.struct"))
        if r.returncode != 0:
            # refused by WienX: the original must not have made usable files either (overflow of the format, no numbers)
            fourth = lambda m: ((d / "orig" / m).read_text(errors="replace").splitlines() + [""] * 4)[3]
            number = lambda x: float(x) if re.fullmatch(r"-?\d*\.?\d+", x) else -1.0
            bad = [m for m in made if "*" not in fourth(m) and len(fourth(m).split()) >= 3 and all(number(x) > 0 for x in fourth(m).split()[:3])]
            refused += 1
            if bad and o.returncode == 0:
                different += 1; print(f"DIFFERENT {path}: WienX refuses ({r.stderr.strip()[-120:]}), the original writes {len(made)} files")
            continue
        ours = sorted(p.name for p in (d / "rust").glob("c_vol_*.struct"))
        bad = [m for m in set(made) | set(ours) if not ((d / "orig" / m).exists() and (d / "rust" / m).exists() and (d / "orig" / m).read_bytes() == (d / "rust" / m).read_bytes())]
        template = (d / "orig/c_initial.struct").read_bytes() == (d / "rust/c_initial.struct").read_bytes()
        if bad or not template or len(made) != len(CHANGES):
            different += 1; print(f"DIFFERENT {path}: {sorted(bad)[:3]} template same: {template}; files {len(made)}/{len(ours)}")
        else:
            same += 1
    print(f"structs: {len(files)} distinct struct files, {len(CHANGES)} volumes each: {same} the same byte for byte, {different} different, {refused} refused by WienX")
    return different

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

failures = sum({"structs": structs, "eos": eos, "series": series}[p]() for p in parts)
sys.exit(1 if failures else 0)
