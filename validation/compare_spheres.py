#!/usr/bin/env python3
"""Compare the spheres check of WienX (`wienx spheres`, radii by hand and nn with a factor) with nn of WIEN2k 24.1.

usage: compare_spheres.py WORKDIR

For struct files of this directory, radii are given by hand in three ways (a little below the file's, another
radius for every inequivalent atom, and ones 30 % above the file's) and nn is asked for the factors 2, 3 and 1.5. WienX
writes the radii with `-rmt`; for the original they are written into a copy of the struct file by this script,
independently. Compared are
  - the radii in the struct file WienX leaves with those asked for (the mapping of the numbers to the atoms),
  - the output of nn (`output` of the answer) with case.outputnn of the original, line by line from the
    Bravais matrix on,
  - what the answer says in numbers (nearest neighbour, distance, sum of the radii, neighbours up to the
    factor with their counts, overlapping pairs) with what the original's output file says.
"""
import json, os, re, shutil, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
ref = os.path.join(here, "..", ".reference", "wienroot")
new = os.path.join(here, "..", "target", "release", "wienx")
work = os.path.abspath(sys.argv[1])
FILES = ["golden/forces_sige/sige.struct", "golden/bands_si/si.struct"]
NAMES = ["pyrite", "nio", "gaas", "rutile_afm", "fe_bcc", "c", "fef2_afm", "mnte_afm", "cuoaf"]

def find(name):
    for top, _, files in os.walk(here):
        if name + ".struct" in files: return os.path.join(top, name + ".struct")

def sites(text):
    """(line number, radius, Z) of every inequivalent atom."""
    out = []
    for n, line in enumerate(text.splitlines()):
        m = re.search(r"RMT=\s*([\d.]+)\s+Z:\s*([\d.]+)", line)
        if m and "NPT=" in line: out.append((n, float(m.group(1)), float(m.group(2))))
    return out

def with_radii(text, radii):
    lines = text.splitlines()
    for (n, _, _), r in zip(sites(text), radii):
        lines[n] = re.sub(r"RMT=\s*[\d.]+ *", lambda m: ("RMT=%10.4f" % r).ljust(len(m.group(0))), lines[n])
    return "\n".join(lines) + "\n"

SYMBOLS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi".split()

def body(text):
    lines = [l.rstrip() for l in text.splitlines()]
    start = next(i for i, l in enumerate(lines) if "Bravais Matrix" in l)
    return lines[start:]

def blocks(text):
    """What the output of nn says for the first of the equivalent atoms of every site."""
    out, current = {}, None
    for line in text.splitlines():
        m = re.match(r" ATOM:\s*(\d+)\s+EQUIV\.\s*(\d+)", line)
        if m:
            current = None
            if m.group(2) == "1": current = out.setdefault(int(m.group(1)), {"neighbours": [], "sum": None, "error": False})
            continue
        if current is None: continue
        if "ERROR !!!" in line: current["error"] = True
        m = re.match(r"\s*SUMS TO\s*([\d.]+)", line)
        if m and current["sum"] is None: current["sum"] = float(m.group(1))
        m = re.match(r" ATOM:\s*(\d+)\s+.*IS\s+([\d.]+) A\.U\.", line)
        if m: current["neighbours"].append((int(m.group(1)), float(m.group(2))))
    return out

def main():
    env = dict(os.environ, OMP_NUM_THREADS="1")
    ok = bad = 0
    def check(tag, good, detail=""):
        nonlocal ok, bad
        if good: ok += 1
        else: bad += 1; print(f"DIFF {tag}: {detail}")
    paths = [os.path.join(here, f) for f in FILES] + [p for p in map(find, NAMES) if p]
    for path in paths:
        text = open(path, encoding="latin-1").read()
        name = os.path.basename(path)[:-7]
        given = sites(text)
        variants = {
            "below": [round(r * 0.97, 4) for _, r, _ in given],
            "each": [round(1.3 + 0.07 * i, 4) for i in range(len(given))],
            "large": [round(min(r * 1.3, 4.9), 4) for _, r, _ in given],
        }
        for (kind, radii), factor in zip(variants.items(), ("2", "3", "1.5")):
            tag = f"{name} {kind} f={factor}"
            top = f"{work}/spheres_{name}_{kind}"; shutil.rmtree(top, ignore_errors=True)
            o, w = f"{top}/o", f"{top}/w"
            os.makedirs(o); os.makedirs(w)
            open(f"{w}/c.struct", "w", encoding="latin-1").write(text)
            open(f"{o}/c.struct", "w", encoding="latin-1").write(with_radii(text, radii))
            listed = ",".join(f"{i + 1}:{SYMBOLS[round(z) - 1]}:{r}" for i, ((_, _, z), r) in enumerate(zip(given, radii)))
            run = subprocess.run([new, "spheres", "c", "-rmt", listed, "-nn", factor], cwd=w, env=env, capture_output=True, text=True, errors="replace")
            if run.returncode != 0:
                check(tag, False, run.stderr.strip()[-300:]); continue
            answer = json.loads(run.stdout.strip().splitlines()[-1])
            if answer["regrouped"]:
                print(f"skipped {tag}: nn groups the atoms anew"); continue
            open(f"{o}/nn.def", "w").write("66,'c.outputnn','unknown','formatted',0\n67,'c.nnshells','unknown','formatted',0\n88,'c.bva','unknown','formatted',0\n20,'c.struct','old','formatted',0\n21,'c.struct_nn','unknown','formatted',0\n")
            subprocess.run([f"{ref}/nn", "nn.def"], cwd=o, input=factor + "\n", env=env, capture_output=True, text=True, errors="replace", timeout=120)
            original = open(f"{o}/c.outputnn", encoding="latin-1").read()
            # the radii are in the file, for the atoms they were given for
            written = [r for _, r, _ in sites(open(f"{w}/c.struct", encoding="latin-1").read())]
            check(tag + " radii written", written == radii, f"{written} for {radii}")
            check(tag + " radii told", [a["rmt"] for a in answer["atoms"]] == radii and all(a["by_hand"] for a in answer["atoms"]))
            a, b = body(original), body(answer["output"])
            first = next((f"line {i}: '{x}' | '{y}'" for i, (x, y) in enumerate(zip(a, b)) if x != y), f"{len(a)} and {len(b)} lines")
            check(tag + " outputnn", a == b, first)
            said = blocks(original)
            errors = sorted(n for n, block in said.items() if block["error"])
            check(tag + " overlapping atoms", errors == sorted({n for pair in answer["overlaps"] for n in pair["atoms"]}), f"{errors} | {answer['overlaps']}")
            check(tag + " valid", answer["valid"] == (not errors))
            if kind == "large": check(tag + " is an overlap", not answer["valid"], "radii 30 % above the file's should overlap")
            for atom in answer["atoms"]:
                block = said[atom["atom"]]
                near = block["neighbours"][0]
                check(f"{tag} atom {atom['atom']} nearest", near[0] == atom["nearest"]["atom"] and abs(near[1] - atom["nearest"]["distance"]) < 6e-6, f"{near} | {atom['nearest']}")
                check(f"{tag} atom {atom['atom']} sum", abs(block["sum"] - atom["nearest"]["sum_of_radii"]) < 6e-6, f"{block['sum']} | {atom['nearest']}")
                check(f"{tag} atom {atom['atom']} status", (atom["status"] == "invalid") == block["error"])
                counted = sum(n["count"] for n in atom["neighbours"])
                check(f"{tag} atom {atom['atom']} neighbours", counted == len(block["neighbours"]), f"{counted} | {len(block['neighbours'])}")
                grouped = [(n["atom"], n["distance"]) for n in atom["neighbours"] for _ in range(n["count"])]
                check(f"{tag} atom {atom['atom']} distances", all(x[0] == y[0] and abs(x[1] - y[1]) < 6e-6 for x, y in zip(grouped, block["neighbours"])), f"{grouped[:4]} | {block['neighbours'][:4]}")
    print(f"{ok} agree, {bad} differ")
    print("all agree" if bad == 0 else "DIFFERENCES")
    return 1 if bad else 0

if __name__ == "__main__":
    sys.exit(main())
