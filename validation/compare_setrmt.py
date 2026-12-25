#!/usr/bin/env python3
"""Compare `wienx setrmt` with setrmt_lapw of WIEN2k 24.1.

usage: compare_setrmt.py WORKDIR [FILTER]

Cases: the struct files of compare_init.py (examples of WIEN2k, si, gaas, the crystals of compare_dstart.py,
every fourth synthetic structure), each with four calls: no option, `-r 3`, `-orig`, and `-a` with radii for
the first two names of the file. `case.struct_setrmt` must be the same file byte for byte, the lines the
script prints must be the same (without those of nn), and so must `case.outputnn` of the nn run inside
(without its first two lines, as in compare_nn.sh). Where the original leaves no file, WienX must fail too.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_init as ci

work, ref, new = ci.work, ci.ref, ci.new

def table(text):
    """What the script itself prints: its table and its notes, not the lines of nn."""
    keep = ("atom  Z", "min and max", "file  ")
    return [l.rstrip() for l in text.splitlines() if l.startswith(keep) or (l[:1] == " " and l[1:2].isdigit())]

def case(arg):
    job, text = arg
    names = []
    for l in text.splitlines():
        if "RMT=" in l and l[:2].strip() not in names: names.append(l[:2].strip())
    given = ",".join(f"{n}:{1.5 + 0.25 * i}" for i, n in enumerate(names[:2]))
    out = []
    for n, options in enumerate(([], ["-r", "3"], ["-orig"]) + ((["-a", given],) if given else ())):
        top = f"{work}/setrmt_{job}_{n}"; shutil.rmtree(top, ignore_errors=True)
        o, w = f"{top}/o/c", f"{top}/w/c"
        for d in (o, w):
            os.makedirs(d); open(f"{d}/c.struct", "w", encoding="latin-1").write(text)
        env = dict(os.environ, WIENROOT=f"{ref}/wienroot", PATH=f"{ref}/wienroot:" + os.environ["PATH"], SCRATCH="./", OMP_NUM_THREADS="1")
        tag = f"{job} {' '.join(options)}".strip()
        try:
            a = subprocess.run(["setrmt_lapw", "c", *options], cwd=o, env=env, capture_output=True, text=True, timeout=300, errors="replace")
        except subprocess.TimeoutExpired:
            out.append((tag, "skipped", "the original does not finish")); continue
        b = subprocess.run([new, "setrmt", "c", *options], cwd=w, capture_output=True, text=True, timeout=300, errors="replace")
        theirs = open(f"{o}/c.struct_setrmt", "rb").read() if os.path.exists(f"{o}/c.struct_setrmt") else None
        ours = open(f"{w}/c.struct_setrmt", "rb").read() if os.path.exists(f"{w}/c.struct_setrmt") else None
        # nn of the original stops on some files and the script goes on with what there is
        broken = not options[:1] == ["-a"] and not (os.path.exists(f"{o}/c.outputnn") and "Bravais" in open(f"{o}/c.outputnn", errors="replace").read())
        if broken or theirs is None:
            kind = "stopped" if b.returncode != 0 else "DIFFERENT END"
            out.append((tag, kind, f"original without a usable output of nn; wienx status {b.returncode}: {(b.stderr.strip().splitlines() or [''])[-1][:150]}"))
            continue
        bad = []
        if b.returncode != 0: bad.append(f"wienx status {b.returncode}: {(b.stderr.strip().splitlines() or [''])[-1][:150]}")
        elif ours != theirs:
            x, y = theirs.splitlines(), (ours or b"").splitlines()
            first = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
            bad.append(f"struct_setrmt differs at line {first + 1}: {x[first][:70] if first < len(x) else b''!r} / {y[first][:70] if first < len(y) else b''!r}")
        if b.returncode == 0 and table(a.stdout) != table(b.stdout):
            x, y = table(a.stdout), table(b.stdout)
            first = next((i for i, (p, q) in enumerate(zip(x, y)) if p != q), min(len(x), len(y)))
            bad.append(f"printed lines differ at {first + 1} of {len(x)}/{len(y)}: {x[first:first + 1]} / {y[first:first + 1]}")
        if b.returncode == 0 and options[:1] != ["-a"]:
            x, y = (open(f"{d}/c.outputnn", errors="replace").read().splitlines()[2:] for d in (o, w))
            if [l.rstrip() for l in x] != [l.rstrip() for l in y]: bad.append("outputnn differs")
        if bad: out.append((tag, "DIFFERENT", "; ".join(bad)))
        else:
            out.append((tag, "identical", len(theirs.splitlines()))); shutil.rmtree(top)
    return out

def main():
    todo = ci.sources()
    with ThreadPoolExecutor(8) as pool:
        results = [r for rs in pool.map(case, todo.items()) for r in rs]
    for tag, kind, what in results:
        if kind not in ("identical", "stopped"): print(f"  {kind}: {tag}: {what}")
    for tag, kind, what in results:
        if kind == "stopped": print(f"  both stop: {tag}: {what}")
    good = [r for r in results if r[1] == "identical"]
    count = lambda k: sum(r[1] == k for r in results)
    print(f"setrmt: {len(good)} of {len(results)} calls identical to setrmt_lapw (struct_setrmt byte for byte, {sum(g[2] for g in good)} lines; "
          f"printed table; outputnn); {count('stopped')} stopped by both; {count('skipped')} skipped; "
          f"{len(results) - len(good) - count('stopped') - count('skipped')} different")

if __name__ == "__main__":
    main()
