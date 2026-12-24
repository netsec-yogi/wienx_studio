#!/usr/bin/env python3
"""Compare `wien2k kgen` with the original kgen: klist, kgen and outputkgenhf must be identical.

usage: compare_kgen.py [EXTRA_STRUCT_DIR]
Every distinct struct file is first completed by the original symmetry program, then seven meshes are made:
by number of points (with and without shift), by divisions, by spacing, full zone, operations from case.ksym, and hybrid output."""
import collections, hashlib, pathlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
here = pathlib.Path(__file__).resolve().parent; root = here.parent.parent
rust = here.parent / "target/release/wienx"; wien = root / "wienx/.reference/wienroot"
subprocess.run(["cargo", "build", "-q", "--release", "--manifest-path", here.parent / "Cargo.toml"], check=True, stderr=subprocess.DEVNULL)
SYM = "66,'c.outputs','unknown','formatted',0\n17,'c.in2_sy','unknown','formatted',0\n20,'c.struct','old','formatted',0\n21,'c.struct_st','unknown','formatted',0\n"
KGEN = "8,'c.klist','unknown','formatted',0\n15,'c.kgen','unknown','formatted',0\n66,'c.outputkgen','unknown','formatted',0\n"
DIV = {"P": (3, 4, 5), "S": (3, 4, 5), "H": (4, 4, 3), "CXY": (4, 4, 3), "CXZ": (3, 4, 3), "CYZ": (4, 3, 3)}

def meshes(lattice, cell):
    d = list(DIV.get(lattice, (4, 4, 4)))
    if lattice in "PS":  # equal divisions along equal axes
        d = [d[cell.index(a)] for a in cell]
    d = [str(n) for n in d]
    return {"n700": ("700\n0\n", ["-n", "700"], ""), "n300shift": ("300\n1\n", ["-n", "300", "-shift"], ""),
            "divisions": (f"0\n{' '.join(d)}\n0\n", ["-div", *d], ""), "spacing": ("-1\n0.09\n1\n", ["-dk", "0.09", "-shift"], ""),
            "full": ("200\n1\n", ["-n", "200", "-shift", "-fbz"], "22,'c.fbz','unknown','formatted',0\n"),
            "ksym": ("150\n1\n", ["-n", "150", "-shift", "-so"], "ksym"),
            "hybrid": ("20\n0\n", ["-n", "20", "-hf"], "10,'c.outputkgenhf','unknown','formatted',0\n")}

def run(cmd, cwd, text=""):
    try: p = subprocess.run(cmd, cwd=cwd, input=text.encode(), capture_output=True, timeout=25); return p.returncode, (p.stderr + p.stdout).decode(errors="replace")
    except subprocess.TimeoutExpired: return None, "timeout"

def one(path):
    out = []
    with tempfile.TemporaryDirectory() as t:
        t = pathlib.Path(t); text = subprocess.run([here / "clean_struct.sh", path], capture_output=True).stdout
        (t / "c.struct").write_bytes(text); (t / "s.def").write_text(SYM)
        code, log = run([wien / "symmetry", "s.def"], t)
        st = t / "c.struct_st"; s = st.read_text() if st.exists() else ""
        if code or "NUMBER OF SYM" not in s: return [("no symmetry", path.name, "", "")]
        for name, (stdin, args, extra) in meshes(s.splitlines()[1][:4].strip(), [s.splitlines()[3][c:c + 10] for c in (0, 10, 20)]).items():
            for k in ("orig", "rust"): (t / name / k).mkdir(parents=True); (t / name / k / ("c.ksym" if name == "ksym" else "c.struct")).write_text(s)
            o, r = t / name / "orig", t / name / "rust"
            source = "20,'c.ksym','old','formatted',0\n" if name == "ksym" else "20,'c.struct','old','formatted',0\n" + extra
            (o / "k.def").write_text(KGEN + source)
            a, alog = run([wien / "kgen", "k.def"], o, stdin); b, blog = run([rust, "kgen", "c", *args], r)
            if a or "KGEN ENDS" not in alog: out.append(("original fails", path.name, name, f"rust exit {b}: " + alog.strip()[:200])); continue
            if b: out.append(("rust fails", path.name, name, blog.strip()[:150])); continue
            bad = []
            for f in ["c.klist", "c.kgen"] + ["c.outputkgenhf"] * (name == "hybrid"):
                x, y = (o / f).read_text(), (r / f).read_text()
                if x.replace("-0.0000000000", " 0.0000000000") != y.replace("-0.0000000000", " 0.0000000000"):
                    d = [(p, q) for p, q in zip(x.splitlines(), y.splitlines()) if p != q][:1]
                    bad.append(f"{f} {len(x.splitlines())}/{len(y.splitlines())} lines {d}")
            out.append(("different" if bad else "same", path.name, name, "; ".join(bad)))
    return out

files = {}
for base in [root / "wien2k-src"] + [pathlib.Path(p) for p in sys.argv[1:]]:
    for p in sorted(base.rglob("*.struct")): files.setdefault(hashlib.md5(p.read_bytes()).digest(), p)
count = collections.Counter()
with ThreadPoolExecutor(12) as ex:
    for results in ex.map(one, sorted(files.values(), key=lambda p: -p.stat().st_size)):
        for kind, name, mesh, note in results:
            count[kind] += 1
            if kind != "same": print(f"{kind}: {name} {mesh}: {note}")
print(dict(count)); sys.exit(count["different"] + count["rust fails"] > 0)
