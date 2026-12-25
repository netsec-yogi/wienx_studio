#!/usr/bin/env python3
"""Check `wienx sgroup -tol T -exact`: structures with rounded positions made exact for their space group.

usage: validate_exact.py WORKDIR [FILTER]

This step is not part of WIEN2k, so there is no original to compare with. What is known is the answer: every
test structure is exact to begin with, and `wienx sgroup` (validated against the original) gives its space
group and its struct file. The structure is then spoiled the way files from outside are:
  round4   positions rounded to 4 decimals, tolerance 0.0002
  round3   positions rounded to 3 decimals and cell edges to 3 decimals, tolerance 0.002
  noise    positions moved at random by up to 3e-5, tolerance 0.0002
and made exact. Each structure is taken as it is and written atom by atom with one sort per element (the
form the application writes). Required:
  1. the struct file has the lattice type, number of sets of atoms and space group of the exact structure;
  2. the program reports no change of a coordinate larger than twice the tolerance;
  3. the original `sgroup` with the tolerance of WIEN2k finds it unchanged (same lattice type, cell volume,
     space group
     and sizes of the sets; it may choose another of the equivalent origins and another order of the atoms),
     and its file is the one `wienx sgroup` writes for it, byte for byte;
  4. `wienx setrmt` and `wienx init` accept it wherever they accept the exact structure (the operations that
     the file lists are found by `symmetry`);
  5. it is the same structure: for every set of atoms the distances to the nearest neighbours that `nn` lists
     (up to 12) agree with those of the exact structure within 6 times the damage times the longest edge
     (checked where the initialisation accepts the structure; elsewhere `nn` stops before listing them).
A spoiled structure may be refused, or come out with a subgroup of its space group (a correct description
with less symmetry, for which 2 to 5 are checked all the same), when the damage is not small against the
tolerance; these cases are listed and counted. More symmetry than the exact structure has is an error."""
import os, re, shutil, subprocess, sys, zlib
from concurrent.futures import ThreadPoolExecutor
import compare_sgroup as cs
work, new, original = cs.work, cs.new, cs.original
only = sys.argv[2] if len(sys.argv) > 2 else ""
INIT = not os.environ.get("NO_INIT")

def rounded(digits, edges):
    def variant(job, text):
        text = re.sub(r"([XYZ]=)([ 0-9.-]{10})", lambda m: f"{m.group(1)}{round(float(m.group(2)), digits):10.8f}", text)
        if not edges: return text
        lines = text.split("\n"); l = lines[3]
        lines[3] = "".join(f"{round(float(l[i:i + 10]), 3):10.6f}" for i in (0, 10, 20)) + l[30:]
        return "\n".join(lines)
    return variant

def moved(job, text):
    """as the noise of compare_sgroup.py, with the coordinates kept in [0, 1) so that they fit their columns"""
    state = [zlib.crc32(job.encode())]
    def move(m):
        state[0] = (state[0] * 1103515245 + 12345) % 2**31
        return f"{m.group(1)}{(float(m.group(2)) + 3e-5 * (state[0] / 2**30 - 1)) % 1:10.8f}"
    return re.sub(r"([XYZ]=)([ 0-9.-]{10})", move, text)

VARIANTS = (("round4", rounded(4, False), "0.0002", 5e-5), ("round3", rounded(3, True), "0.002", 5e-4), ("noise", moved, "0.0002", 3e-5))

def run(cmd, cwd): return subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=900)
def said(r): return ((r.stderr + r.stdout).decode(errors="replace").strip().splitlines() or [""])[-1][:150]
def positions(text): return [float(x) for l in text.splitlines() if "X=" in l and l[8:9] == ":" for x in (l[12:22], l[25:35], l[38:48])]

def sets(text):
    """the positions of each set of equivalent atoms"""
    out = []
    for l in text.splitlines():
        if "X=" in l and l[8:9] == ":":
            if l.startswith("ATOM"): out.append([])
            out[-1].append((float(l[12:22]), float(l[25:35]), float(l[38:48])))
    return out

notes = []

def volume(text):
    """volume of the cell written in the struct file"""
    import math
    a, b, c, *angles = (float(text.splitlines()[3][i:i + 10]) for i in range(0, 60, 10))
    ca, cb, cg = (math.cos(math.radians(x)) for x in angles)
    return a * b * c * math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)

def operations(text):
    """operations of the space group: those listed times the translations of the centring"""
    listed = int(re.search(r"(?m)^ *(\d+) +NUMBER OF SYMMETRY OPERATIONS", text).group(1))
    return listed * {"F": 4, "B": 2, "C": 2, "R": 1, "H": 1, "P": 1}[text.splitlines()[1][0]]

def neighbours(d):
    """for every set of atoms: element, and the distances to its nearest neighbours as nn lists them"""
    try: text = open(f"{d}/c.outputnn", encoding="latin-1").read()
    except OSError: return None
    out = []
    for block in re.split(r"\n ATOM: +\d+ +EQUIV\. +", text)[1:]:
        if not block.startswith("1 "): continue
        element = re.sub(r"[^A-Za-z]", "", block[3:13])
        out.append((element, [float(x) for x in re.findall(r" IS +([0-9]+\.[0-9]+) A\.U\.", block.split("\n\n")[0])]))
    return sorted(out) or None

def distance_between(a, b):
    """largest difference of a neighbour distance: every set of atoms of one structure against the set of the
    same element of the other that is most like it, in both directions (a subgroup splits sets)"""
    def apart(p, q):
        n = min(len(p), len(q), 12)  # nn lists none for an atom far from all others
        return max(abs(x - y) for x, y in zip(p[:n], q[:n])) if n else 0.0
    one_way = lambda x, y: max(min((apart(p, q) for e, q in y if e == element), default=9.0) for element, p in x)
    return max(one_way(a, b), one_way(b, a))

def initialises(d):
    """setrmt and init, as a calculation does"""
    a = run([new, "setrmt", "c"], d)
    if a.returncode: return False, "setrmt: " + said(a)
    shutil.copy(f"{d}/c.struct_setrmt", f"{d}/c.struct")
    b = run([new, "init", "c", "-prec", "0"], d)
    return b.returncode == 0, said(b)

def one(arg):
    job, text = arg
    top = f"{work}/exact_{job}"; shutil.rmtree(top, ignore_errors=True)
    ref = f"{top}/ref"; os.makedirs(ref); open(f"{ref}/c.struct", "w", encoding="latin-1").write(text)
    if run([new, "sgroup", "c"], ref).returncode: shutil.rmtree(top); return [(job, "no reference", "")]
    exact = open(f"{ref}/c.struct_sgroup", encoding="latin-1").read()
    shutil.copy(f"{ref}/c.struct_sgroup", f"{ref}/c.struct")
    ref_ok, _ = initialises(ref) if INIT else (True, "")
    out = []
    for tag, spoil, tol, damage in VARIANTS:
        name = f"{job}+{tag}"; d = f"{top}/{tag}"; os.makedirs(d)
        open(f"{d}/c.struct", "w", encoding="latin-1").write(spoil(job, text))
        r = run([new, "sgroup", "c", "-tol", tol, "-exact"], d)
        if r.returncode: out.append((name, "refused", said(r))); continue
        made = open(f"{d}/c.struct_sgroup", encoding="latin-1").read()
        change = float(re.search(r"largest changes: ([0-9.]+)", r.stdout.decode()).group(1))
        kind = "recovered"
        if made.splitlines()[1] != exact.splitlines()[1]:
            # a subgroup is a correct, less economical description; anything else is an error
            what = f"{made.splitlines()[1].strip()} instead of {exact.splitlines()[1].strip()}"
            if len(sets(made)) < len(sets(exact)) or operations(made) > operations(exact): out.append((name, "MORE SYMMETRY", what)); continue
            kind = "less symmetry found"; notes.append((name, what))
        if change > 2 * float(tol): out.append((name, "LARGE CHANGE", f"{change:.2e}")); continue
        o, w = f"{d}/o", f"{d}/w"
        for x in (o, w): os.makedirs(x); shutil.copy(f"{d}/c.struct_sgroup", f"{x}/c.struct")
        a = run([original, "-wi", "c.struct", "-wo", "c.struct_sgroup", "-set-TOL=0.00001"], o)
        b = run([new, "sgroup", "c"], w)
        if a.returncode or b.returncode: out.append((name, "NOT STABLE", said(a if a.returncode else b))); continue
        theirs = open(f"{o}/c.struct_sgroup", encoding="latin-1").read()
        if theirs != open(f"{w}/c.struct_sgroup", encoding="latin-1").read(): out.append((name, "PROGRAMS DIFFER", "")); continue
        if theirs.splitlines()[1] != made.splitlines()[1] or abs(volume(theirs) - volume(made)) > 1e-5 * volume(made) or sorted(len(x) for x in sets(theirs)) != sorted(len(x) for x in sets(made)):
            out.append((name, "NOT STABLE", "the original finds another lattice, cell, group or sets")); continue
        far = None
        if INIT:
            shutil.copy(f"{d}/c.struct_sgroup", f"{d}/c.struct")
            ok, message = initialises(d)
            if ref_ok and not ok: out.append((name, "INIT FAILS", message)); continue
            mine, wanted = neighbours(d), neighbours(ref)
            if ok and ref_ok and mine is not None and wanted is not None:  # nn stops early where spheres cannot be placed
                edge = max(float(exact.splitlines()[3][i:i + 10]) for i in (0, 10, 20))
                far = distance_between(mine, wanted)
                if far > 6 * damage * edge: out.append((name, "OTHER STRUCTURE", f"neighbour distances differ by {far:.2e} bohr, allowed {6 * damage * edge:.2e}")); continue
        out.append((name, kind if ref_ok or not INIT else kind + ", init refuses both", (far, change)))
    if not any(k.isupper() for _, k, _ in out): shutil.rmtree(top)
    return out

def main():
    todo = {}
    for job, text in cs.sources().items():
        if only and only not in job: continue
        if job[:1] == "g" and job[1:4].isdigit() and not job.endswith("_0"): continue  # one of the three settings
        todo[job] = text
        d = f"{work}/exact_expand_{job}"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        open(f"{d}/c.struct", "w", encoding="latin-1").write(text)
        e = run([new, "struct", "expand", "c.struct", "-elements"], d); shutil.rmtree(d)
        if e.returncode == 0 and len(positions(e.stdout.decode("latin-1"))) <= 3 * 64: todo[job + "+atoms"] = e.stdout.decode("latin-1")
    with ThreadPoolExecutor(14) as pool: results = [r for rs in pool.map(one, todo.items()) for r in rs]
    kinds = {}
    for job, kind, detail in results:
        kinds.setdefault(kind, []).append(job)
        if kind.isupper(): print(f"{kind:18} {job}: {detail}")
    for name, what in sorted(notes)[:40]: print(f"less symmetry found  {name}: {what}")
    for kind in ("refused",):
        for tag, *_ in VARIANTS:
            jobs = [(j, d) for j, k, d in results if k == kind and j.endswith("+" + tag)]
            if jobs: print(f"{kind}, {tag}: {len(jobs)}, e.g. {jobs[0][0]}: {jobs[0][1]}")
    reasons = {}
    for j, k, d in results:
        if k == "refused": reasons[re.sub(r"\d+", "N", d.replace("invalid input: ", ""))[:90]] = reasons.get(re.sub(r"\d+", "N", d.replace("invalid input: ", ""))[:90], 0) + 1
    for reason, n in sorted(reasons.items(), key=lambda x: -x[1])[:8]: print(f"refused {n}: {reason}")
    for tag, _, tol, damage in VARIANTS:
        mine = [(k, d) for j, k, d in results if j.endswith("+" + tag)]
        good = [d for k, d in mine if k.startswith("recovered")]
        less = [d for k, d in mine if k.startswith("less")]
        good_or_less = good + less
        print(f"{tag} (tolerance {tol}): {len(good)} of {len(mine)} recovered, {len(less)} as a subgroup" + (f"; largest difference of a neighbour distance to the exact structure {max((d[0] for d in good_or_less if d[0] is not None), default=0):.2e} bohr, largest change made {max(d[1] for d in good_or_less):.2e}" if good_or_less else ""))
    print(f"{len(results)} cases: " + ", ".join(f"{len(v)} {k}" for k, v in sorted(kinds.items())))
    sys.exit(1 if any(k.isupper() for k in kinds) else 0)

if __name__ == "__main__": main()
