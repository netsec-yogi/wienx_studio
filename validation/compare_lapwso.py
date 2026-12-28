#!/usr/bin/env python3
"""Compare spin-orbit coupling in second variation with WIEN2k 24.1: `x lapwso` against `wienx lapwso`.

usage: compare_lapwso.py WORKDIR [NAME ...]

Cases (all, or those named): crystals of every lattice of WIEN2k, with heavy and light atoms, with and without
inversion (complex eigenvectors), with several atoms in a set and local rotations; some of them spin-polarized.
Each is initialised by init_lapw of WIEN2k, given the potential of its starting density by `x lapw0` and its
eigenvectors by `x lapw1` (for both spins if spin-polarized).

For every case several case.inso: the template, other directions of the magnetization, all eigenvalues instead of
those of an energy window, a larger and a smaller llmax, the first atom without coupling, a limit on the number of
states, eigenvalues without eigenvectors, and for spin-polarized cases the potential averaged over the spins.

Two comparisons for every case.inso:
  same    `wienx lapwso` reads the files of the original's lapw1. Compared with those of the original:
          case.scfso byte for byte; case.outputso but for its lines about time and memory, numbers to 2e-7;
          the heads of the eigenvector files (energies, k-points, lists of plane waves) byte for byte; the
          eigenvalues of case.energyso, case.energysodn (the files that lapw2 reads) and case.energydum as
          numbers; the share of each spin in the states (case.normsoup, case.normsodn) and the eigenvectors
          themselves, both spin components, by the projector on every group of degenerate states: single
          eigenvectors are fixed only up to a phase, and up to a rotation among degenerate ones.
  whole   `wienx lapw1` and then `wienx lapwso` (the template only): the eigenvalues against those of the original
          chain; the two lapw1 differ in the last digits of their eigenvalues (DECISIONS D-017).

JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import os, re, shutil, struct, sys
from concurrent.futures import ThreadPoolExecutor
import compare_bands as cb
ds = cb.ds

work, new, sh = cb.work, cb.new, cb.sh
AL = cb.AL
HEAVY = {
    "pb_fcc": ("F", (9.35, 9.35, 9.35, 90, 90, 90), [("Pb", 82, 2.5, 5e-6, [(0, 0, 0)])]),
    "ba_bcc": ("B", (9.49, 9.49, 9.49, 90, 90, 90), [("Ba", 56, 2.5, 1e-5, [(0, 0, 0)])]),
    "tl_hcp": ("H", (6.53, 6.53, 10.44, 90, 90, 120), [("Tl", 81, 2.5, 5e-6, [(1/3, 2/3, .25), (2/3, 1/3, .75)])]),
    "hgte_zb": ("F", (12.21, 12.21, 12.21, 90, 90, 90), [("Hg", 80, 2.5, 5e-6, [(0, 0, 0)]), ("Te", 52, 2.5, 1e-5, [(.25, .25, .25)])]),
    "fept_l10": ("P", (5.15, 5.15, 7.0, 90, 90, 90), [("Fe", 26, 2.3, 5e-5, [(0, 0, 0)]), ("Pt", 78, 2.4, 5e-6, [(.5, .5, .5)])]),
    "co_hcp": ("H", (4.74, 4.74, 7.69, 90, 90, 120), [("Co", 27, 2.2, 5e-5, [(1/3, 2/3, .25), (2/3, 1/3, .75)])]),
}
CRYSTALS = dict(cb.CRYSTALS, **HEAVY)
# name -> spin-polarized; the other cases are done without spin polarization
POLARIZED = {"fe_bcc_sp": "fe_bcc", "fept_l10_sp": "fept_l10", "co_hcp_sp": "co_hcp", "rutile_sp": "rutile", "hgte_zb_sp": "hgte_zb",
             "cu_o_cxz_sp": "cu_o_cxz"}
# what the original does without WFFIL in case.inso is recorded as defect D-39
TOLERANCE = {"energy": 1e-9, "vector": 1e-6, "norm": 1e-6, "whole": 2e-6, "text": 2e-7}

def inso(mode="WFFIL", llmax=4, kpot=0, emin=-10.0, emax=1.5, direction=(0, 0, 1), off=(), limit=None):
    w = [mode, f" {llmax}  1  {kpot}                      llmax,ipr,kpot", f" {emin:.4f}   {emax:.5f}           emin,emax (output energy window)",
         "   {:.1f}  {:.1f}  {:.1f}                 direction of magnetization (lattice vectors)".format(*direction),
         " 0                           number of atoms for which RLO is added",
         f" {len(off)} " + " ".join(str(a) for a in off) + " 0 0 0 0      number of atoms for which SO is switch off; atoms"]
    if limit: w.append(f" {limit}")
    return "\n".join(w) + "\n"

def variants(atoms, polarized):
    v = [("template", inso()),
         ("110 all", inso(direction=(1, 1, 0), emax=10.0, llmax=6)),
         ("111 limit", inso(direction=(1, 1, 1), limit=14, off=(1,) if atoms > 1 else ())),
         ("100 values", inso(mode="ENFIL", direction=(1, 0, 0), llmax=3, emin=-2.0, emax=1.0)),
         ("oblique", inso(direction=(1, 2, 3), emin=-1.0, emax=0.9))]
    if polarized: v.append(("averaged", inso(kpot=1, direction=(1, 0, 1))))
    return v

def records(path):
    """The records of an unformatted file of gfortran."""
    data = open(path, "rb").read(); at, out = 0, []
    while at < len(data):
        n = struct.unpack_from("<i", data, at)[0]
        out.append(data[at + 4:at + 4 + n]); at += n + 8
    return out

def vectors(path, atoms):
    """case.vectorso: the bytes of its heads, and per k-point the eigenvalues and eigenvectors (lists of complex)."""
    r = records(path); heads = r[:2 * atoms]; at = 2 * atoms; points = []
    while at < len(r):
        n, ne = struct.unpack_from("<ii", r[at], 34)
        heads += r[at:at + 2]; at += 2
        e, v = [], []
        for _ in range(ne):
            e.append(struct.unpack_from("<d", r[at], 4)[0])
            x = struct.unpack(f"<{2 * n}d", r[at + 1]); v.append([complex(x[2 * i], x[2 * i + 1]) for i in range(n)])
            at += 2
        points.append((e, v))
    return heads, points

def energies(path, atoms):
    """A formatted energy file: its lines before the k-points, and per k-point its head and the eigenvalues."""
    lines = open(path).read().splitlines(); head = lines[:2 * atoms]; at = 2 * atoms; points = []
    while at < len(lines):
        ne = int(lines[at][73:79])
        points.append((lines[at], [float(l.split()[1]) for l in lines[at + 1:at + 1 + ne]])); at += 1 + ne
    return head, points

def groups(e, gap=1e-6):
    """Groups of eigenvalues that lie closer than `gap` to their neighbours: (first, one past the last)."""
    out, first = [], 0
    for i in range(1, len(e) + 1):
        if i == len(e) or e[i] - e[i - 1] > gap: out.append((first, i)); first = i
    return out

def gram(a, b):
    return sum(abs(sum(x.conjugate() * y for x, y in zip(u, v))) ** 2 for u in a for v in b)

def projector_difference(a, b):
    """|P_a - P_b| / |P_a| in the Frobenius norm, P the sum of |v><v| over the vectors of a group."""
    aa, bb, ab = gram(a, a), gram(b, b), gram(a, b)
    return (max(aa + bb - 2 * ab, 0.0) / aa) ** 0.5 if aa > 0 else 0.0

SKIP = re.compile(r"memory usage|^\s*(meigve|abclm|h_|s_|vec|vect|rest):|Totmem|:TOTMEM|Computation time|Seclr4|TIME|^\s*(read|hmsec|write):")
NUMBER = re.compile(r"-?\d+\.\d+(?:E[-+]\d+)?")

def output_lines(text):
    out, lines = [], text.splitlines()
    for i, l in enumerate(lines):
        # the last line about the time is followed by an empty one
        if SKIP.search(l) or (i > 0 and "HAMILTextra" in lines[i - 1]): continue
        out.append(l.rstrip())
    return out

def blank_size(line):
    """The head of a k-point in an energy file without its number of basis functions."""
    return line[:67] + line[73:]

def same_text(a, b, tolerance):
    """Two texts are the same but for numbers that differ by less than the tolerance (relative above 1)."""
    if len(a) != len(b): return f"{len(a)} lines against {len(b)}"
    for x, y in zip(a, b):
        if x == y: continue
        if NUMBER.sub("#", x) != NUMBER.sub("#", y): return f"'{x[:70]}' against '{y[:70]}'"
        for p, q in zip(NUMBER.findall(x), NUMBER.findall(y)):
            p, q = float(p), float(q)
            if abs(p - q) > tolerance * max(1.0, abs(p)): return f"'{x[:70]}' against '{y[:70]}'"
    return None

OUT = ["scfso", "outputso", "energydum", "normsodn", "normsoup", "energysodn", "vectorsodn"]

def case(name):
    polarized = name in POLARIZED
    crystal = CRYSTALS[POLARIZED.get(name, name)]
    c = "c"; top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True); os.makedirs(d)
    open(f"{d}/c.struct", "w").write(ds.struct(name, *crystal))
    atoms = len(crystal[2])
    sp = "-sp" if polarized else ""
    code, out = sh(f"init_lapw -b {sp} -numk 60 -rkmax 5.5 > init.log 2>&1 && x lapw0 > lapw0.log 2>&1", d)
    if code or not os.path.exists(f"{d}/c.vsp{'up' if polarized else ''}"): return name, ["the original could not prepare the case"], {}
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    spins = ["up", "dn"] if polarized else [""]
    up = "-up" if polarized else ""
    for s in spins:
        code, out = sh(f"x lapw1 {complex_} {'-' + s if s else ''}", d)
        if code or "LAPW1 END" not in out: return name, [f"lapw1 of the original: {out.strip()[-150:]}"], {}
    files = OUT + [f"energyso{spins[0]}", f"vectorso{spins[0]}"]
    bad, seen = [], {"same": 0, "energy": 0.0, "vector": 0.0, "norm": 0.0, "states": 0, "groups": 0, "degenerate": 0, "complex": bool(complex_)}
    reference = {}
    for label, text in variants(atoms, polarized):
        # without eigenvectors the original sets up its matrix without the plane waves and gets other
        # eigenvalues (D-39): its run with eigenvectors is what wienx is compared with
        values_only = not text.startswith("WFFIL")
        open(f"{d}/{c}.inso", "w").write("WFFIL" + text[5:])
        for f in files:
            if os.path.exists(f"{d}/{c}.{f}"): os.remove(f"{d}/{c}.{f}")
        code, out = sh(f"x lapwso {complex_} {up}", d)
        if code or "LAPWSO END" not in out: bad.append(f"{label}: lapwso of the original: {out.strip()[-150:]}"); continue
        o = f"{d}/original_{label.replace(' ', '_')}"; os.makedirs(o)
        for f in files: shutil.move(f"{d}/{c}.{f}", f"{o}/{c}.{f}")
        if label == "template": reference = energies(f"{o}/{c}.energyso{spins[0]}", atoms)
        open(f"{d}/{c}.inso", "w").write(text)
        if values_only:
            code, out = sh(f"x lapwso {complex_} {up}", d)
            if code == 0 and "LAPWSO END" in out:
                a, b = energies(f"{o}/{c}.energyso{spins[0]}", atoms)[1], energies(f"{d}/{c}.energyso{spins[0]}", atoms)[1]
                wrong = [len(x[1]) for x in a] != [len(x[1]) for x in b] or max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p[1], q[1])) > 1e-6
                seen["defect"] = seen.get("defect", 0) + wrong
        code, out = sh(f"{new} lapwso {c} {complex_} {up}", d)
        if code: bad.append(f"{label}: wienx lapwso: {out.strip()[-300:]}"); continue
        before = len(bad)
        if open(f"{d}/{c}.scfso").read() != open(f"{o}/{c}.scfso").read(): bad.append(f"{label}: case.scfso differs")
        theirs = open(f"{o}/{c}.outputso").read()
        if values_only: theirs = theirs.replace("S-O eigenvectors and eigenvalues", "S-O eigenvalues only")
        why = same_text(output_lines(theirs), output_lines(open(f"{d}/{c}.outputso").read()), TOLERANCE["text"])
        if why: bad.append(f"{label}: case.outputso differs: {why}")
        # eigenvalues
        for f in (f"energyso{spins[0]}", "energysodn", "energydum"):
            (h1, p1), (h2, p2) = energies(f"{o}/{c}.{f}", atoms), energies(f"{d}/{c}.{f}", atoms)
            size = blank_size if values_only else (lambda l: l)
            if h1 != h2 or [size(p[0]) for p in p1] != [size(p[0]) for p in p2]: bad.append(f"{label}: the heads of case.{f} differ"); continue
            if values_only and any(int(p[0][67:73]) != (f == "energydum") for p in p2): bad.append(f"{label}: case.{f} announces eigenvectors")
            if [len(p[1]) for p in p1] != [len(p[1]) for p in p2]: bad.append(f"{label}: case.{f} has other numbers of eigenvalues"); continue
            delta = max((abs(x - y) for a, b in zip(p1, p2) for x, y in zip(a[1], b[1])), default=0.0)
            seen["energy"] = max(seen["energy"], delta)
            if delta > TOLERANCE["energy"]: bad.append(f"{label}: eigenvalues of case.{f} differ by {delta:.1e} Ry")
        # eigenvectors and the shares of the spins, by groups of degenerate states
        pairs = []
        for f in ("vectorsodn", f"vectorso{spins[0]}"):
            (h1, p1), (h2, p2) = vectors(f"{o}/{c}.{f}", atoms), vectors(f"{d}/{c}.{f}", atoms)
            if values_only:
                if any(len(x) for p in p2 for x in p[1]): bad.append(f"{label}: case.{f} holds eigenvectors")
            elif h1 != h2: bad.append(f"{label}: the heads of case.{f} differ")
            pairs.append((p1, p2))
        norms = [[[float(x) for x in open(f"{w}/{c}.normso{s}").read().split()] for s in ("dn", "up")] for w in (o, d)]
        if len(bad) == before:
            at = 0
            for k in range(len(pairs[0][0])):
                e = pairs[0][0][k][0]
                both = [[pairs[0][w][k][1][j] + pairs[1][w][k][1][j] for j in range(len(e))] for w in (0, 1)]
                for first, last in groups(e):
                    seen["groups"] += 1; seen["degenerate"] += last - first > 1
                    if not values_only:
                        delta = projector_difference(both[0][first:last], both[1][first:last])
                        seen["vector"] = max(seen["vector"], delta)
                        if delta > TOLERANCE["vector"]: bad.append(f"{label}: eigenvectors of k-point {k + 1}, states {first + 1} to {last}, differ by {delta:.1e}"); break
                    for s in (0, 1):
                        delta = abs(sum(norms[0][s][at + first:at + last]) - sum(norms[1][s][at + first:at + last]))
                        seen["norm"] = max(seen["norm"], delta)
                        if delta > TOLERANCE["norm"]: bad.append(f"{label}: the share of spin {s + 1} at k-point {k + 1}, states {first + 1} to {last}, differs by {delta:.1e}"); break
                at += len(e); seen["states"] += len(e)
            if len(norms[0][0]) != at or len(norms[1][0]) != at: bad.append(f"{label}: case.normsodn has another length")
        if len(bad) == before: seen["same"] += 1
        else:
            m = f"{d}/wienx_{label.replace(' ', '_')}"; os.makedirs(m)
            for f in files: shutil.copy(f"{d}/{c}.{f}", f"{m}/{c}.{f}")
    seen["variants"] = len(variants(atoms, polarized))
    # the whole chain of wienx
    if reference:
        open(f"{d}/{c}.inso", "w").write(inso())
        code, out = sh(" && ".join(f"{new} lapw1 {c} {complex_} {'-' + s if s else ''}" for s in spins) + f" && {new} lapwso {c} {complex_} {up}", d)
        if code: bad.append(f"whole: wienx lapw1 and lapwso: {out.strip()[-300:]}")
        else:
            h, p = energies(f"{d}/{c}.energyso{spins[0]}", atoms)
            if [len(x[1]) for x in p] != [len(x[1]) for x in reference[1]]: bad.append("whole: other numbers of eigenvalues")
            else:
                seen["whole"] = max((abs(x - y) for a, b in zip(p, reference[1]) for x, y in zip(a[1], b[1])), default=0.0)
                if seen["whole"] > TOLERANCE["whole"]: bad.append(f"whole: eigenvalues differ by {seen['whole']:.1e} Ry")
    return name, bad, seen

def main():
    names = sys.argv[2:] or list(CRYSTALS) + list(POLARIZED)
    total = {"same": 0, "variants": 0, "states": 0, "groups": 0, "degenerate": 0, "defect": 0}; worst = {"energy": 0.0, "vector": 0.0, "norm": 0.0, "whole": 0.0}
    failed = 0; complex_ = 0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, seen in pool.map(case, names):
            for k in total: total[k] += seen.get(k, 0)
            for k in worst: worst[k] = max(worst[k], seen.get(k, 0.0))
            complex_ += seen.get("complex", False)
            print(f"{name:<14} {'ok' if not bad else 'DIFFERENT'}  {seen.get('same', 0)}/{seen.get('variants', 0)} inputs, eigenvalues {seen.get('energy', 0.0):.1e} Ry, "
                  f"eigenvectors {seen.get('vector', 0.0):.1e}, spin shares {seen.get('norm', 0.0):.1e}, whole chain {seen.get('whole', 0.0):.1e} Ry"
                  + (" (complex)" if seen.get("complex") else ""), flush=True)
            for b in bad: print("    " + b)
            failed += bool(bad)
    print(f"\n{len(names)} cases ({complex_} with complex eigenvectors), {failed} with differences; {total['same']} of {total['variants']} runs of wienx lapwso "
          f"on the files of the original's lapw1 agree with the original:\n{total['states']} states in {total['groups']} groups ({total['degenerate']} degenerate); "
          f"eigenvalues to {worst['energy']:.1e} Ry, eigenvectors (projectors on the groups) to {worst['vector']:.1e}, shares of the spins to {worst['norm']:.1e};\n"
          f"wienx lapw1 and wienx lapwso against the original chain: eigenvalues to {worst['whole']:.1e} Ry;\n"
          f"eigenvalues without eigenvectors: compared with the original's run with eigenvectors; its own run without them gives other eigenvalues in {total['defect']} cases (D-39)")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
