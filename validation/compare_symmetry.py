#!/usr/bin/env python3
"""Compare `wien2k symmetry` with the original symmetry program on every distinct struct file.

usage: compare_symmetry.py [EXTRA_STRUCT_DIR]
Compared: space-group operations (rotations in order, translations up to a lattice vector), order of
the lattice point group, site operations, point groups, lattice harmonics, local rotation matrices,
ISPLIT, positions, GMAX, and the key messages in case.outputs."""
import collections, hashlib, pathlib, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
here = pathlib.Path(__file__).resolve().parent; root = here.parent.parent
rust = here.parent / "target/release/wienx"; orig = root / "wienx/.reference/wienroot/symmetry"
subprocess.run(["cargo", "build", "-q", "--release", "--manifest-path", here.parent / "Cargo.toml"], check=True, stderr=subprocess.DEVNULL)
DEF = "66,'c.outputs','unknown','formatted',0\n17,'c.in2_sy','unknown','formatted',0\n20,'c.struct','old','formatted',0\n21,'c.struct_st','unknown','formatted',0\n"
# Differences explained in docs/RUST_MIGRATION_ROADMAP.md
KNOWN = {"gc57_6", "gc57_6s", "gc57_6F", "gc87_12", "gc87_12s", "gc87_12F", "gh48_12", "gh48_12s", "crb2", "s", "test"}
CENTRE = {"F": [(0, .5, .5), (.5, 0, .5), (.5, .5, 0)], "B": [(.5, .5, .5)], "CXY": [(.5, .5, 0)], "CXZ": [(.5, 0, .5)], "CYZ": [(0, .5, .5)]}

def run(cmd, cwd):
    try: return subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=25)
    except subprocess.TimeoutExpired: return None

def read(d):
    """Everything that is compared, as plain data"""
    st = (d / "c.struct_st").read_text().splitlines(); lat = st[1][:4].strip(); r = {}
    k = 4; sites = []
    for _ in range(int(st[1][27:30])):
        idx = int(st[k][4:8]); mult = int(st[k + 1][15:17]); isplit = int(st[k + 1][34:36])
        pos = [tuple(float(st[j][c:c + 10]) for c in (12, 25, 38)) for j in [k] + list(range(k + 2, k + 1 + mult))]
        k += 1 + mult
        rot = [[float(st[k + i][20 + 10 * j:30 + 10 * j]) for j in range(3)] for i in (1, 2, 3)]
        sites.append((idx, isplit, pos, rot)); k += 4
    n = int(st[k][:4]); ops = []
    for i in range(n):
        b = st[k + 1 + 4 * i: k + 5 + 4 * i]
        ops.append((tuple(l[:6] for l in b[:3]), tuple(float(l[6:17]) for l in b[:3])))
    out = (d / "c.outputs").read_text()
    r["positions"] = [s[2] for s in sites]; r["isplit"] = [s[:2] for s in sites]; r["local rotation"] = [s[3] for s in sites]
    r["rotations"] = [o[0] for o in ops]; r["translations"] = [o[1] for o in ops]; r["in2"] = (d / "c.in2_sy").read_text().split("\n")
    r["site operations"] = [[l.split("#")[1].split() for l in p.splitlines() if "operation #" in l] for p in re.split(r"\n ATOM: ", out)[1:]]
    r["point groups"] = re.findall(r"pointgroup is (\S+)", out)
    r["messages"] = [" ".join(m.split()) for m in re.findall(r"PGLSYM: ORDER.*|PGBSYM.*|.*nsym found.*|.*this is operation.*|ERROR: MULT.*", out)]
    return lat, r

def close(a, b, tol):
    if isinstance(a, float): return abs(a - b) <= tol
    return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b)) if isinstance(a, (list, tuple)) else a == b

def same_translation(lat, a, b):
    return any(all(abs((x - y - c) - round(x - y - c)) < 2e-4 for x, y, c in zip(a, b, cen)) for cen in [(0, 0, 0)] + CENTRE.get(lat, []))

def one(path):
    with tempfile.TemporaryDirectory() as t:
        t = pathlib.Path(t); text = subprocess.run([here / "clean_struct.sh", path], capture_output=True).stdout
        for k in ("orig", "rust"): (t / k).mkdir(); (t / k / "c.struct").write_bytes(text)
        (t / "orig/symmetry.def").write_text(DEF)
        a = run([orig, "symmetry.def"], t / "orig"); b = run([rust, "symmetry", "c"], t / "rust")
        if a is None: return "timeout", path.name, "original did not finish"
        if b is None: return "different", path.name, "Rust did not finish"
        if a.returncode: return ("both refuse" if b.returncode == 2 else "original fails"), path.name, (a.stderr.decode() + a.stdout.decode()).strip()[-90:]
        if b.returncode == 2: return "Rust refuses", path.name, b.stderr.decode().strip()[:150]
        try: (lat, x), (_, y) = read(t / "orig"), read(t / "rust")
        except Exception as e: return "unreadable", path.name, repr(e)
        bad = []; note = ""
        for k in x:
            if k == "translations":
                if len(x[k]) == len(y[k]) and all(same_translation(lat, p, q) for p, q in zip(x[k], y[k])):
                    if not close(x[k], y[k], 2e-8): note = "equivalent translations"
                else: bad.append(k)
            elif not close(x[k], y[k], 2e-7): bad.append(k)
        if bad:
            err = "original reports ERROR; " if "ERROR" in " ".join(x["messages"]) else ""
            show = lambda v: [(p, q) for p, q in zip(v[0], v[1]) if p != q][:1]
            return "different", path.name, err + "; ".join(f"{k}: {str(show((x[k], y[k])))[:170]}" for k in bad)
        return "same", path.name, note

files = {}
for base in [root / "wien2k-src"] + [pathlib.Path(p) for p in sys.argv[1:]]:
    for p in sorted(base.rglob("*.struct")): files.setdefault(hashlib.md5(p.read_bytes()).digest(), p)
count = collections.Counter()
with ThreadPoolExecutor(6) as ex:
    for kind, name, note in ex.map(one, sorted(files.values(), key=lambda p: -p.stat().st_size)):
        if kind in ("different", "unreadable") and name[:-7] in KNOWN: kind, note = "explained", ""
        count[note if note.startswith("equivalent") else kind] += 1
        if kind not in ("same", "explained"): print(f"{kind}: {name}: {note.splitlines()[0] if note else ''}")
print(dict(count)); sys.exit(count["different"] + count["unreadable"] > 0)
