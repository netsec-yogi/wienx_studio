#!/usr/bin/env python3
"""Momentum matrix elements, the dielectric function and its static limit against optic, joint and kram.

    compare_optic.py WORKDIR [case...]

The reference installation (.reference/wienroot) needs optic, opticc, joint and kram beside WIEN2k 24.1
(.reference/build_reference.sh builds them). The reference programs run with one thread: the last digits of
case.symmat depend on the number of threads.

cases: gaas (lattice F, no inversion: complex), zno (lattice H, xx and zz differ), si (inversion: real), ni
(two spins, a metal: the tetrahedra that the Fermi surface cuts). For each the original cycle, then lapw1,
lapw2 -fermi, optic, joint, kram of the original with the templates (two columns, 0.1 eV broadening). Then:

  (a) `wienx optic -as-wien2k` on the files of the original: case.symmat and the complex elements of
      case.mommat2. That switch leaves out what optic of WIEN2k 24.1 leaves out (D-068). The elements of the
      original carry an error of up to 1e-5 at all k-points but the first (its table of the step function).
  (b) `wienx optic` as it is: how far its elements are from the original's, the imaginary parts of the diagonal
      elements of both (the momentum is Hermitian: they are zero), and how far the dielectric function moves.
  (c) `wienx joint` on case.symmat, case.weight and case.kgen of the original: case.joint.
  (d) `wienx kram` on case.joint of the original: every file it writes, and their heads.
  (e) joint of the original reading case.symmat of `wienx optic -as-wien2k`.
  (f) `wienx epsilon` (insulators): against the static limit from the chain optic, joint, kram of WienX without
      broadening on the same k-points and states; for the metal it has to refuse.
  (g) `wienx optics` (what the application plots): the curves of case.optics.json against the chain lapw1,
      lapw2 -fermi, optic, joint, kram of WienX on the same k-points and states with the same broadening, the two
      spins added as addjoint-updn_lapw adds them; and that the files of the k-mesh of the cycle are put back.
      case.joint agrees to the digits of case.symmat; the spectra to about 1e-4, because kram of the chain reads
      energies rounded to 1e-5 eV from case.joint, which a broadening of 0.1 eV turns into that much.
"""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys

here = pathlib.Path(__file__).resolve().parent
wienx = here.parent / "target/release/wienx"
wienroot = here.parent / ".reference/wienroot"
work = pathlib.Path(sys.argv[1]).resolve()
cases = sys.argv[2:] or ["gaas", "zno", "si", "ni"]
env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "4"))
ref = dict(env, WIENROOT=str(wienroot), PATH=f"{wienroot}:{os.environ['PATH']}", SCRATCH="./", EDITOR="cat")
failed = []

# the cells of GaAs and wurtzite ZnO are those of compare_berry.py
_berry = (here / "compare_berry.py").read_text()
GAAS, ZNO = (re.search(rf'^{which} = """(.*?)"""', _berry, re.S | re.M).group(1) for which in ("GAAS", "ZNO"))

# name: struct text, k-points of the original cycle, spins, k-points and upper limit for (f), charge convergence
CASES = {
    "gaas": (GAAS, "200", False, 1000, 3.0, "0.0001"),
    "zno": (ZNO, "200", False, 300, 3.0, "0.0005"),
    "si": ((here / "golden/phonons_si/si.struct").read_text(), "200", False, 1000, 3.0, "0.0001"),
    "ni": ((here / "golden/hubbard_ni/ni.struct").read_text(), "500", True, 500, 3.0, "0.0001"),
}


def run(d, *cmd, original=False, may_fail=False, threads=None):
    if original:
        e = dict(ref, OMP_NUM_THREADS=threads) if threads else ref
        return subprocess.run(["bash", "-c", "ulimit -s unlimited; " + " ".join(cmd)], cwd=d, env=e, capture_output=True, text=True)
    out = subprocess.run([str(wienx), *cmd], cwd=d, env=env, capture_output=True, text=True)
    if out.returncode != 0 and not may_fail:
        sys.exit(f"wienx {' '.join(cmd)} in {d}:\n{out.stdout[-2000:]}\n{out.stderr[-2000:]}")
    return out


def report(ok, text):
    print(("ok      " if ok else "DIFFERS ") + text, flush=True)
    if not ok: failed.append(text)


def original(d, name, struct, numk, sp, cc):
    """The cycle of the original and its optics chain with the templates."""
    spins = ["up", "dn"] if sp else [""]
    if all((d / f"{name}.epsilon{s}").exists() for s in spins):
        return
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    (d / f"{name}.struct").write_text(struct)
    run(d, "init_lapw", "-b", "-numk", numk, *(["-sp"] if sp else []), original=True)
    c = "-c" if (d / f"{name}.in1c").exists() and (d / f"{name}.in1c").stat().st_size > 0 else ""
    if not sp:
        # dstart of the original is not deterministic: sometimes it ends without its last lines
        for _ in range(20):
            if "Normalization of interstitial" in (d / f"{name}.outputd").read_text(errors="replace"): break
            run(d, "x", "dstart", c, original=True)
    out = run(d, "runsp_lapw" if sp else "run_lapw", "-ec", "0.000001", "-cc", cc, original=True)
    if out.returncode != 0:
        sys.exit(f"{name}: the cycle of the original failed:\n{out.stdout[-1500:]}")
    for extension in ["inop", "injoint", "inkram"]:
        shutil.copy(wienroot / f"SRC_templates/case.{extension}", d / f"{name}.{extension}")
    inop = (d / f"{name}.inop").read_text().replace("\nOFF", "\nON ")
    (d / f"{name}.inop").write_text(inop)
    for s in spins:
        run(d, "x", "lapw1", c, f"-{s}" if s else "", original=True, threads="1")
    for s in spins:
        flag = f"-{s}" if s else ""
        for step in (["lapw2", c, "-fermi", flag], ["optic", c, flag], ["joint", flag], ["kram", flag]):
            out = run(d, "x", *step, original=True, threads="1")
            if out.returncode != 0:
                sys.exit(f"{name}: x {' '.join(step)} of the original failed:\n{out.stdout[-1500:]}{out.stderr[-1500:]}")
    for s in spins:
        if not (d / f"{name}.epsilon{s}").exists():
            sys.exit(f"{name}: the original wrote no {name}.epsilon{s}")


def columns(path):
    return [[float(x) for x in line.split()] for line in path.read_text().splitlines() if line.strip() and not line.startswith("#")]


def heads(path):
    return [line.rstrip() for line in path.read_text().splitlines()[:9] if line.startswith("#")]


def compare_columns(a, b):
    """Largest difference over all columns but the first, relative to the largest value of its column; and of the
    first (the energies) as it is."""
    a, b = columns(a), columns(b)
    if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
        return float("inf"), float("inf")
    worst = 0.0
    for i in range(1, len(a[0])):
        largest = max(abs(row[i]) for row in a) or 1.0
        worst = max(worst, max(abs(x[i] - y[i]) for x, y in zip(a, b)) / largest)
    return worst, max(abs(x[0] - y[0]) for x, y in zip(a, b))


def symmat(path):
    out = []
    for line in path.read_text().split("\n")[1:]:
        if "KP:" in line or not line.strip(): continue
        out.append([float(line[11 + 13 * i:24 + 13 * i]) for i in range((len(line) - 11) // 13)])
    return out


def mommat(path):
    out, k = {}, 0
    for line in path.read_text().splitlines():
        if "KP:" in line:
            k = int(line.split()[1]); continue
        p = line.split()
        if len(p) == 9:
            try: out[(k, int(p[0]), int(p[1]))] = [complex(float(p[2 + 2 * i]), float(p[3 + 2 * i])) for i in range(3)]
            except ValueError: pass
    return out


def linked(d, source, name, extensions):
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    for extension in extensions:
        if (source / f"{name}.{extension}").exists():
            shutil.copy(source / f"{name}.{extension}", d / f"{name}.{extension}")


def spectra(name, o, c, sp, points, above):
    """(g): what `wienx optics` writes for the plot against the chain of the separate programs."""
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    h = work / name / "spectra" / name
    linked(h, o, name, extensions)
    out = run(h, "optics", name, "-numk", str(points), "-de", str(above), may_fail=True)
    if out.returncode != 0:
        report(False, f"(g) {name}: wienx optics failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((h / f"{name}.optics.json").read_text())
    kept = all((h / f"{name}.{x}").read_bytes() == (o / f"{name}.{x}").read_bytes() for x in ["klist", "kgen", "in1c" if c else "in1"])
    left = sorted(x.name for x in h.iterdir() if x.name.endswith(".of_the_mesh"))
    g = work / name / "chain_ev" / name
    linked(g, o, name, extensions)
    in1 = g / f"{name}.in1{'c' if c else ''}"
    lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in in1.read_text().splitlines()]
    in1.write_text("\n".join(lines) + "\n")
    (g / f"{name}.inop").write_text("99999 1\n-1000.0 1000.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
    # the energies of the file: every second point of the mesh of joint
    # case.injoint gives them in Ry whatever the unit of the output; the Rydberg of joint is a single precision number
    rydberg = 13.605697631835938
    step = (found["energies_ev"][1] - found["energies_ev"][0]) / 2 / rydberg
    (g / f"{name}.injoint").write_text(f"    1  9999 9999\n   0.0000    {step:.8f}   {found['transitions_up_to_ev'] / rydberg + 0.4 * step:.8f}\neV\n     4\n     6\n")
    (g / f"{name}.inkram").write_text(f"  {found['broadening_ev']}\n  0.0\n  0\n")
    spins = ["up", "dn"] if sp else [""]
    flags = lambda s: [f"-{s}"] if s else []
    run(g, "kgen", name, "-n", str(points))
    for s in spins: run(g, "lapw1", name, *c, *flags(s))
    for s in spins: run(g, "lapw2", name, *c, "-fermi", *flags(s))
    for s in spins:
        run(g, "optic", name, *c, *flags(s)); run(g, "joint", name, *flags(s))
    if sp:
        # addjoint-updn_lapw: three lines of head, an energy of 13 characters, columns of 19
        up, dn = ((g / f"{name}.joint{s}").read_text().splitlines() for s in spins)
        if len(up) != len(dn):
            report(False, f"(g) {name}: the joint files of the two spins have {len(up)} and {len(dn)} lines"); return
        rows = up[:3]
        for a, b in zip(up[3:], dn[3:]):
            rows.append(a[:13] + "".join(f" {float(a[13 + 19 * i:32 + 19 * i]) + float(b[13 + 19 * i:32 + 19 * i]):18.8E}" for i in range(6)))
        (g / f"{name}.joint").write_text("\n".join(rows) + "\n")
    run(g, "kram", name)
    table = columns(g / f"{name}.epsilon")
    energies = found["energies_ev"]
    order = ["xx", "yy", "zz", "xy", "xz", "yz"]
    worst, said = 0.0, []
    if len(table) < len(energies) or max(abs(table[i][0] - e) for i, e in enumerate(energies)) > 2e-5:
        report(False, f"(g) {name}: the energies of case.optics.json are not those of the chain"); return
    for component in found["components"]:
        for member in component["members"]:
            m = order.index(member)
            for key, column in (("epsilon_re", 1 + 2 * m), ("epsilon_im", 2 + 2 * m)):
                largest = max(abs(row[column]) for row in table[:len(energies)]) or 1.0
                worst = max(worst, max(abs(table[i][column] - v) for i, v in enumerate(component[key])) / largest)
        said.append(component["label"])
    # the other curves follow from these two: the files of kram written beside the JSON are compared with the chain's
    others = max(compare_columns(h / f"{name}.{x}", g / f"{name}.{x}")[0] for x in ["sigmak", "absorp", "eloss", "refraction", "reflectivity"])
    joint = compare_columns(h / f"{name}.joint", g / f"{name}.joint")[0]
    report(joint <= 2e-5 and worst <= 2e-4 and others <= 2e-3 and kept and not left,
           f"(g) {name}: wienx optics, {points} k-points, states up to {above} Ry, {len(energies)} energies up to {energies[-1]:.2f} eV, components {'; '.join(said)}"
           f"{', metal' if found['metal'] else ''}{', two spins added' if sp else ''}: case.joint against the chain's {joint:.1e} of the largest value; the dielectric function "
           f"{worst:.1e} and the files of the other spectra {others:.1e} (kram of the chain reads the energies from case.joint, which has them to 1e-5 eV; wienx optics "
           f"keeps them in full); files of the cycle {'put back' if kept and not left else 'NOT put back'}")


def one(name):
    struct, numk, sp, points, above, cc = CASES[name]
    o = work / name / "original" / name
    original(o, name, struct, numk, sp, cc)
    c = ["-c"] if (o / f"{name}.in1c").exists() and (o / f"{name}.in1c").stat().st_size > 0 else []
    for s in (["up", "dn"] if sp else [""]):
        flag = [f"-{s}"] if s else []
        label = f"{name}{' ' + s if s else ''}"
        states = ["struct", "inop", "in1", "in1c", f"vsp{s}", f"vector{s}", "injoint", "inkram", f"weight{s}", "kgen"]
        # (a) as WIEN2k
        a = work / name / f"as{s}" / name
        linked(a, o, name, states)
        run(a, "optic", name, *c, *flag, "-as-wien2k")
        theirs, ours = symmat(o / f"{name}.symmat{s}"), symmat(a / f"{name}.symmat{s}")
        same = len(theirs) == len(ours)
        worst = max(abs(x - y) for r, q in zip(theirs, ours) for x, y in zip(r, q)) if same else float("inf")
        report(same and worst <= 1e-5, f"(a) {label}: case.symmat of wienx optic -as-wien2k, {len(theirs)} pairs of bands: largest difference {worst:.1e}")
        m_theirs, m_as = mommat(o / f"{name}.mommat2{s}"), mommat(a / f"{name}.mommat2{s}")
        worst = max(abs(x - y) for key in m_theirs for x, y in zip(m_theirs[key], m_as.get(key, [9e9] * 3)))
        # planew of the original fills its table of the step function for the first k-point and reads a margin of
        # two that it never fills at the later ones: its elements are off by up to 1e-5 there
        report(m_theirs.keys() == m_as.keys() and worst <= 3e-5, f"(a) {label}: the complex elements, {len(m_theirs)} pairs: largest difference {worst:.1e}")
        # (b) in full
        b = work / name / f"full{s}" / name
        linked(b, o, name, states)
        run(b, "optic", name, *c, *flag)
        m_full = mommat(b / f"{name}.mommat2{s}")
        worst, at = max((max(abs(x - y) for x, y in zip(m_theirs[key], m_full[key])), key) for key in m_theirs)
        imaginary = lambda m: max(abs(v.imag) for key, p in m.items() if key[1] == key[2] for v in p)
        report(imaginary(m_full) <= 5e-5,
               f"(b) {label}: wienx optic in full: imaginary parts of the diagonal elements at most {imaginary(m_full):.1e} "
               f"(the original: {imaginary(m_theirs):.1e}); largest difference to the original {worst:.2e} in bands {at[1]}, {at[2]} of k-point {at[0]}")
        run(b, "joint", name, *flag); run(b, "kram", name, *flag)
        moved, _ = compare_columns(o / f"{name}.epsilon{s}", b / f"{name}.epsilon{s}")
        report(moved <= 1e-2, f"(b) {label}: the dielectric function below 13.6 eV from the full elements differs from the original's by at most {moved:.1e} of its largest value")
        # (c) joint
        j = work / name / f"joint{s}" / name
        linked(j, o, name, ["struct", "injoint", f"symmat{s}", f"weight{s}", "kgen"])
        run(j, "joint", name, *flag)
        worst, energies = compare_columns(o / f"{name}.joint{s}", j / f"{name}.joint{s}")
        report(worst <= 2e-7 and energies == 0.0 and heads(o / f"{name}.joint{s}") == heads(j / f"{name}.joint{s}"),
               f"(c) {label}: case.joint of wienx joint on the files of the original: largest difference {worst:.1e} of the largest value, energies {energies:.0e} "
               f"(pi is a single precision number in joint: 5.6e-8)")
        # (d) kram
        k = work / name / f"kram{s}" / name
        linked(k, o, name, ["inkram", f"joint{s}"])
        run(k, "kram", name, *flag)
        worst, same_heads = 0.0, True
        for extension in ["epsilon", "sigmak", "absorp", "eloss", "refraction", "reflectivity", "sumrules"]:
            difference, energies = compare_columns(o / f"{name}.{extension}{s}", k / f"{name}.{extension}{s}")
            worst = max(worst, difference, energies)
            same_heads = same_heads and heads(o / f"{name}.{extension}{s}") == heads(k / f"{name}.{extension}{s}")
        report(worst == 0.0 and same_heads, f"(d) {label}: the seven files of wienx kram on case.joint of the original: largest difference {worst:.1e}, heads {'the same' if same_heads else 'differ'}")
        # (e) the original reads our file
        e = work / name / f"read{s}" / name
        linked(e, o, name, ["struct", "injoint", f"weight{s}", "kgen"])
        shutil.copy(a / f"{name}.symmat{s}", e / f"{name}.symmat{s}")
        out = run(e, "x", "joint", *flag, original=True, threads="1")
        if (e / f"{name}.joint{s}").exists() and (e / f"{name}.joint{s}").stat().st_size > 0:
            worst, _ = compare_columns(o / f"{name}.joint{s}", e / f"{name}.joint{s}")
            report(worst <= 2e-5, f"(e) {label}: joint of the original on case.symmat of wienx optic -as-wien2k: largest difference {worst:.1e} of the largest value")
        else:
            report(False, f"(e) {label}: joint of the original did not read case.symmat of wienx: {out.stdout[-300:]}")
    spectra(name, o, c, sp, points, above)
    # (f) the static limit
    f = work / name / "static" / name
    extensions = ["struct", "in1", "in1c", "in2", "in2c", "vsp", "vspup", "vspdn", "vns", "vnsup", "vnsdn", "clmsum", "clmup", "clmdn", "klist", "kgen"]
    linked(f, o, name, extensions)
    out = run(f, "epsilon", name, "-k", str(points), "-de", str(above), may_fail=True)
    if sp:
        report(out.returncode != 0 and "insulator only" in out.stderr + out.stdout, f"(f) {name}: wienx epsilon refuses the metal")
        return
    if out.returncode != 0:
        report(False, f"(f) {name}: wienx epsilon failed: {(out.stdout + out.stderr)[-400:]}"); return
    found = json.loads((f / f"{name}.epsilon0.json").read_text())
    kept = all((f / f"{name}.{x}").read_bytes() == (o / f"{name}.{x}").read_bytes() for x in ["klist", "kgen", "in1c" if c else "in1"])
    # the chain on the same k-points and states: in1 with the limit, all bands, six columns, no broadening
    g = work / name / "chain" / name
    linked(g, o, name, extensions)
    in1 = g / f"{name}.in1{'c' if c else ''}"
    lines = in1.read_text().splitlines()
    lines = [f"K-VECTORS FROM UNIT:4   -9.0{above:10.1f} 99999   emin / de (emax=Ef+de) / nband" if line.startswith("K-VECTORS") else line for line in lines]
    in1.write_text("\n".join(lines) + "\n")
    (g / f"{name}.inop").write_text("99999 1\n-1000.0 1000.0 9999\n6\n1\n2\n3\n4\n5\n6\nOFF\n")
    (g / f"{name}.injoint").write_text(f"    1  9999 9999\n   0.0000    0.00100   {found['transitions_up_to_ry']:.4f}\nryd\n     4\n     6\n")
    (g / f"{name}.inkram").write_text("  0.0\n  0.0\n  0\n")
    run(g, "kgen", name, "-n", str(points)); run(g, "lapw1", name, *c); run(g, "lapw2", name, *c, "-fermi")
    run(g, "optic", name, *c); run(g, "joint", name); run(g, "kram", name)
    first = columns(g / f"{name}.epsilon")[0]
    chain = [first[1], first[3], first[5]]
    ours = [found["tensor"][i][i] for i in range(3)]
    worst = max(abs(x - y) / x for x, y in zip(chain, ours))
    report(worst <= 2e-3 and kept,
           f"(f) {name}: wienx epsilon, {points} k-points, states up to {above} Ry: {ours[0]:.4f} {ours[1]:.4f} {ours[2]:.4f}; the chain optic, joint, kram without "
           f"broadening at {first[0]:.4f} Ry: {chain[0]:.4f} {chain[1]:.4f} {chain[2]:.4f} (largest difference {worst:.1e}); gap {found['gap_ry']:.4f} Ry, "
           f"sum rule {found['sum_rule_electrons']:.2f} of {found['valence_electrons']:.0f} electrons; in1, klist and kgen {'put back' if kept else 'NOT put back'}")


for case in cases:
    if case not in CASES: sys.exit(f"unknown case {case}")
    one(case)
print("all agree" if not failed else f"{len(failed)} differ")
sys.exit(1 if failed else 0)
