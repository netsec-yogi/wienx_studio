#!/usr/bin/env python3
"""Compare the irreducible representations of the eigenstates with WIEN2k 24.1: `x irrep` against `wienx irrep`.

usage: compare_irrep.py WORKDIR [CASEDIR ...]

Cases: the crystals of compare_bands.py (every lattice of WIEN2k; with and without inversion, with and without
screw axes and glide planes), a zincblende crystal, a simple tetragonal and a simple hexagonal one, each
initialised by init_lapw of WIEN2k and given the potential of its starting density by `x lapw0`; and every
CASEDIR, the directory of a calculation of WIEN2k that holds a potential (with case.vspup both spins are done,
with case.in1c the complex programs are used).

k-points: the usual path of `wienx kpath` with 40 points, and a list of single points: the centre, points on the
surface of the zone, points without symmetry and one whose three components have large denominators.

Three comparisons for every list and spin:
  exact   `wienx irrep` reads case.vector of the original's `lapw1 -band`: case.irrep and case.outputir must be
          those of the original byte for byte (but for the date in the first line and the time in the last);
  lines   `wienx spaghetti` with the original's case.irrep and case.output1: every line between two
          eigenvalues of neighbouring k-points (CASE.spaghetti_links) must be one that the original draws and the
          other way round; the original here is a copy of its spaghetti with one added statement that writes the
          two ends of every line it draws (.reference/SRC_spaghetti_links);
  whole   case.irrep from `wienx lapw1 -band` and `wienx irrep`: the eigenvalues of the two lapw1 differ in
          their last digits (DECISIONS D-017), so the energies are compared as numbers; point groups, classes,
          degeneracies and the numbers of the representations must be the same.

JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import os, re, shutil, sys
from concurrent.futures import ThreadPoolExecutor
import compare_bands as cb
ds = cb.ds

work, new, sh = cb.work, cb.new, cb.sh
links = f"{cb.here}/../.reference/bin/spaghetti_links"
AL = cb.AL
X6, Y6 = 0.35, 0.12
CRYSTALS = dict(cb.CRYSTALS,
                zns_zb=("F", (10.22, 10.22, 10.22, 90, 90, 90), [("Zn", 30, 2.1, 5e-5, [(0, 0, 0)]), ("S", 16, 1.9, 1e-4, [(.25, .25, .25)])]),
                al_tet=("P", (5.4, 5.4, 7.0, 90, 90, 90), AL), al_hex=("H", (5.4, 5.4, 8.6, 90, 90, 120), AL),
                # space group P6/m: k-points of the groups C6h, C6 and C3h, whose tables are wrong in the original (D-38)
                al_p6m=("H", (14.0, 14.0, 5.2, 90, 90, 120), [("Al", 13, 2.0, 1e-4, [(X6, Y6, 0), (-Y6, X6 - Y6, 0), (Y6 - X6, -X6, 0),
                                                                                   (-X6, -Y6, 0), (Y6, Y6 - X6, 0), (X6 - Y6, X6, 0)])]))
CORRECTED = ("C6h", "C6 ", "C3h")

def klist(rows):
    out = [f"{'':<10}{k[0]:5d}{k[1]:5d}{k[2]:5d}{k[3]:5d}  2.0" for k in rows]
    out[0] += "-8.00 8.00"
    return "\n".join(out) + "\nEND\n"

POINTS = klist([(0, 0, 0, 1), (1, 0, 0, 2), (1, 1, 0, 2), (1, 1, 1, 2), (0, 0, 1, 2), (1, 2, 3, 8), (0, 0, 1, 7), (3, 5, 0, 11),
                (1, 1, 1, 3), (2, 2, 0, 5), (1, 0, 0, 1)])
# a k-point whose three components have the denominator 1000: the integers of the original overflow (D-37)
LARGE = klist([(123, 457, 789, 1000)])

def overflows(k):
    """Whether the 32-bit integers of the original's kptin.f overflow for this k-point (three numbers)."""
    isk, ids, den = [], [], 1
    for i, x in enumerate(k):
        j = 1
        while j < 8000 and abs(j * x - round(j * x)) > 1 / 8000: j += 1
        if abs(x) < 1 / 8000: isk.append(0); ids.append(1)
        else: isk.append(int(round(j * x))); ids.append(j)
        den = ids[i] if i == 0 else den * ids[i]
        if den >= 2**31: return True
    # the plane waves are (K + k) times the denominator, K up to some tens
    return any(abs(n * den) >= 2**31 for n in isk) or 64 * den >= 2**31

def without_overflow(text):
    """The k-list without the k-points at which the original overflows, and how many these are."""
    rows, dropped = [], 0
    for l in text.splitlines():
        if l.startswith("END") or not l.strip(): rows.append(l); continue
        n = [int(l[10 + 5 * i:15 + 5 * i]) for i in range(4)]
        if overflows([x / n[3] for x in n[:3]]): dropped += 1
        else: rows.append(l)
    if dropped and rows and "-8.00 8.00" not in rows[0] and len(rows[0]) <= 35: rows[0] = rows[0][:35].ljust(35) + "-8.00 8.00"
    return "\n".join(rows) + "\n", dropped

def body(text):
    """A file of irrep without the date at its head and the time at its end."""
    return [l for l in text.splitlines()[1:] if "TOTAL TIME" not in l]

def blocks(text):
    """The parts of a file of irrep, one per k-point (the head of the file first)."""
    out = [[]]
    for l in body(text):
        if "# k number" in l or l.startswith("*" * 80): out.append([])
        out[-1].append(l)
    return out

def corrected(original, mine):
    """Both files differ only at k-points of the groups whose tables WienX has corrected; how many these are, or None."""
    a, b = blocks(original), blocks(mine)
    if len(a) != len(b): return None
    n = 0
    for x, y in zip(a, b):
        if x == y: continue
        text = "\n".join(x)
        if not any(f"point group is {g}" in text or f"   {g}" in text for g in CORRECTED): return None
        if "??" in "\n".join(y): return None
        n += 1
    return n

def records(text):
    """case.irrep as lines of words, the energies apart."""
    lines, energies = [], []
    for l in text.splitlines()[1:]:
        m = re.fullmatch(r"(\s*\d+\s+\d+)\s*(-?\d+\.\d{6})((?:\s+-?\d+\s+\d+){4})\s*", l)
        if m: lines.append((m.group(1).split(), m.group(3).split())); energies.append(float(m.group(2)))
        else: lines.append(l.split("#")[0].split() if "k-vector" not in l else l.split()[:1])
    return lines, energies

def case(job):
    name, source = job
    c = "c" if source is None else os.path.basename(source.rstrip("/"))
    top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True)
    if source is None:
        os.makedirs(d)
        open(f"{d}/c.struct", "w").write(ds.struct(name, *CRYSTALS[name]))
        code, out = sh("init_lapw -b -numk 100 -rkmax 6 > init.log 2>&1 && x lapw0 > lapw0.log 2>&1", d)
        if code or not os.path.exists(f"{d}/c.vsp"): return name, ["the original could not prepare the case"], {}
    else:
        keep = lambda _, names: [n for n in names if "broyd" in n or "vector" in n or n.endswith(".old")]
        shutil.copytree(source, d, ignore=keep)
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    spins = ["up", "dn"] if os.path.exists(f"{d}/{c}.vspup") and os.path.getsize(f"{d}/{c}.vspup") else [""]
    fermi = 0.5
    if os.path.exists(f"{d}/{c}.scf"):
        found = re.findall(r":FER.*=\s*(-?[\d.]+)", open(f"{d}/{c}.scf").read())
        if found: fermi = float(found[-1])
    bad, seen = [], {"exact": 0, "whole": 0, "same": 0, "delta": 0.0, "points": 0, "named": 0, "groups": set()}
    code, out = sh(f"{new} kpath {c} -points 40", d)
    if code: return name, [f"wienx kpath: {out.strip()[-200:]}"], seen
    path, dropped = without_overflow(open(f"{d}/{c}.klist_band").read())
    seen["dropped"] = dropped
    for label, klist in (("path", path), ("points", POINTS), ("large", LARGE)):
        open(f"{d}/{c}.klist_band", "w").write(klist)
        for spin in spins:
            s = f"-{spin}" if spin else ""
            if label == "large":
                # the original gives no names here (or wrong ones); a k-point without symmetry has one representation
                code, out = sh(f"x lapw1 -band {complex_} {s} && x irrep {s}", d)
                wrong = code != 0 or "IRREP END" not in out or "??" in open(f"{d}/{c}.outputir{spin}", errors="replace").read()
                seen["defect"] = seen.get("defect", 0) + wrong
                code, out = sh(f"{new} irrep {c} {s}", d)
                rows = [l.split() for l in open(f"{d}/{c}.irrep{spin}").read().splitlines()[1:]] if code == 0 else []
                levels = [r for r in rows if len(r) == 11]
                if code or not levels or " C1 " not in open(f"{d}/{c}.irrep{spin}").read() or any(r[1] != "1" or r[3:5] != ["1", "1"] for r in levels):
                    bad.append(f"large{s}: wienx irrep does not name every state G1 at a k-point without symmetry: {out.strip()[-200:]}")
                else: seen["large"] = seen.get("large", 0) + 1
                continue
            files = [f"{c}.irrep{spin}", f"{c}.outputir{spin}"]
            for f in files:
                if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
            code, out = sh(f"x lapw1 -band {complex_} {s}", d)
            if code or "LAPW1 END" not in out: bad.append(f"{label}{s}: lapw1 of the original: {out.strip()[-120:]}"); continue
            code, out = sh(f"x irrep {s}", d)
            if "IRREP END" not in out:
                # where the original stops, wienx must stop too
                code2, out2 = sh(f"{new} irrep {c} {s}", d)
                if code2 == 0: bad.append(f"{label}{s}: irrep of the original stops ({out.strip()[-80:]}), wienx irrep does not")
                else: seen["stops"] = seen.get("stops", 0) + 1; seen.setdefault("why", []).append(f"{label}{s}: {out.strip().splitlines()[-1][-70:] if out.strip() else ''} | {out2.strip()[-110:]}")
                continue
            original = [open(f"{d}/{f}", errors="replace").read() for f in files]
            code, out = sh(f"{new} irrep {c} {s}", d)
            if code: bad.append(f"{label}{s}: wienx irrep: {out.strip()[-300:]}"); continue
            for f, o in zip(files, original):
                mine = open(f"{d}/{f}").read()
                if body(mine) == body(o): seen["exact"] += 1
                elif name == "al_p6m" and corrected(o, mine) is not None:
                    seen["exact"] += 1; seen["corrected"] = seen.get("corrected", 0) + corrected(o, mine)
                    seen["unnamed"] = seen.get("unnamed", 0) + o.count("??")
                else:
                    bad.append(f"{label}{s}: {f} differs")
                    open(f"{d}/{label}_{f}.original", "w").write(o); shutil.copy(f"{d}/{f}", f"{d}/{label}_{f}.wienx")
            exact = open(f"{d}/{files[0]}").read()
            # the lines of the band structure: the original (a copy that reports every line it draws) against
            # wienx spaghetti, both with the original's case.irrep and case.output1
            open(f"{d}/{files[0]}", "w").write(original[0])
            open(f"{d}/{c}.insp", "w").write(cb.insp(fermi, 0).replace("-14.0  8.0  2 ", "-900.  900. 2 "))
            for f in ("fort.77", f"{c}.spaghetti{spin}_links"):
                if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
            code, out = sh(f"x spaghetti {s} -d > /dev/null 2>&1; {links} {spin}spaghetti.def", d)
            code2, out2 = sh(f"{new} spaghetti {c} {s}", d)
            if "SPAGH END" not in out:
                if code2 == 0: bad.append(f"{label}{s}: spaghetti of the original stops ({out.strip()[-80:]}), wienx spaghetti does not")
                else: seen["nolines"] = seen.get("nolines", 0) + 1; seen.setdefault("why", []).append(f"{label}{s} spaghetti: {out.strip().splitlines()[-1][-60:]} | {out2.strip()[-130:]}")
            elif code2: bad.append(f"{label}{s}: wienx spaghetti with case.irrep: {out2.strip()[-300:]}")
            else:
                theirs = [l.split() for l in open(f"{d}/fort.77").read().splitlines()]
                ours = [l.split() for l in open(f"{d}/{c}.spaghetti{spin}_links").read().splitlines()[1:]]
                if theirs == ours: seen["links"] = seen.get("links", 0) + len(ours); seen["crossings"] = seen.get("crossings", 0) + sum(l[1] != l[2] for l in ours)
                else:
                    bad.append(f"{label}{s}: the lines between the bands differ ({len(theirs)} of the original, {len(ours)} of wienx)")
                    shutil.copy(f"{d}/fort.77", f"{d}/{label}{spin}_links.original"); shutil.copy(f"{d}/{c}.spaghetti{spin}_links", f"{d}/{label}{spin}_links.wienx")
            groups = re.findall(r"^   (\S+)\s+\d+\s+\d+\s+# pnt-grp", original[0], re.M)
            seen["points"] += len(groups); seen["named"] += sum(g != "Nop" for g in groups); seen["groups"] |= set(groups)
            code, out = sh(f"{new} lapw1 {c} -band {complex_} {s} && {new} irrep {c} {s}", d)
            if code: bad.append(f"{label}{s}: wienx lapw1 and irrep: {out.strip()[-300:]}"); continue
            mine = open(f"{d}/{files[0]}").read()
            # where WienX has corrected a table, the names are compared with those from the original's eigenvectors
            (a, ea), (b, eb) = records(exact if name == "al_p6m" else original[0]), records(mine)
            seen["whole"] += 1; seen["same"] += body(mine) == body(original[0])
            if a != b:
                at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                bad.append(f"{label}{s}: {files[0]} after wienx lapw1 differs in line {at + 2}")
                open(f"{d}/{label}_{files[0]}.original", "w").write(original[0]); shutil.copy(f"{d}/{files[0]}", f"{d}/{label}_{files[0]}.whole")
                continue
            delta = max((abs(x - y) for x, y in zip(ea, eb)), default=0.0)
            seen["delta"] = max(seen["delta"], delta)
            if delta > 2e-6: bad.append(f"{label}{s}: {files[0]} after wienx lapw1: an energy differs by {delta:.1e} Ry")
    if not bad: shutil.rmtree(top)
    return name, bad, seen

def main():
    jobs = [(n, None) for n in CRYSTALS] + [(os.path.basename(os.path.dirname(os.path.dirname(a.rstrip("/")))) + "_" + os.path.basename(a.rstrip("/")), os.path.abspath(a)) for a in sys.argv[2:]]
    only = os.environ.get("ONLY")
    if only: jobs = [j for j in jobs if j[0] in only.split(",")]
    total = {"exact": 0, "whole": 0, "same": 0, "delta": 0.0, "points": 0, "named": 0, "stops": 0, "dropped": 0, "defect": 0, "large": 0, "corrected": 0, "unnamed": 0, "links": 0, "crossings": 0, "nolines": 0}; failed = 0; groups = set()
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, seen in pool.map(case, jobs):
            for k in ("exact", "whole", "same", "points", "named", "stops", "dropped", "defect", "large", "corrected", "unnamed", "links", "crossings", "nolines"): total[k] += seen.get(k, 0)
            total["delta"] = max(total["delta"], seen.get("delta", 0.0)); groups |= seen.get("groups", set())
            print(f"{name:<24} {'ok' if not bad else 'DIFFERENT'}  exact {seen.get('exact', 0)}, whole {seen.get('same', 0)}/{seen.get('whole', 0)} identical, "
                  f"{seen.get('named', 0)} of {seen.get('points', 0)} k-points named, groups {' '.join(sorted(seen.get('groups', [])))}", flush=True)
            for w in seen.get("why", []): print("    both stop: " + w)
            for b in bad: print("    " + b)
            failed += bool(bad)
    print(f"\n{len(jobs)} cases, {failed} with differences; {total['exact']} files of wienx irrep identical to the original's on the same case.vector "
          f"({total['points']} k-points, {total['named']} of them with names; point groups: {' '.join(sorted(groups - {'Nop'}))});\n"
          f"after wienx lapw1: {total['whole']} files case.irrep with the same groups, classes, degeneracies and representations, {total['same']} of them identical, "
          f"largest difference of an energy {total['delta']:.1e} Ry;\nlists of k-points at which the original stops and wienx irrep too: {total['stops']};\n"
          f"k-points left out of the paths because the integers of the original overflow: {total['dropped']}; a k-point with three denominators of 1000: "
          f"the original gives no or wrong names in {total['defect']} runs, wienx irrep names every state in {total['large']};\n"
          f"k-points of the groups C6h, C6 and C3h where the files differ because WienX has corrected the tables: {total['corrected']} parts of files "
          f"(the original leaves {total['unnamed']} levels there without a name, wienx irrep none);\n"
          f"lines of the band structure with the original's case.irrep: {total['links']} lines are those the original draws, "
          f"{total['crossings']} of them between eigenvalues of different number; lists at which the spaghetti of the original stops and wienx too: {total['nolines']}")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
