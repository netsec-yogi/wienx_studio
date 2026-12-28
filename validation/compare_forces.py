#!/usr/bin/env python3
"""Compare the forces of `wienx lapw2` (mode FOR of case.in2) with the original: compare_forces.py WORKDIR [CASE ...]

Crystals in which atoms have free coordinates (and some in which symmetry forbids every force), with and without
inversion symmetry, with and without spin polarization. The original prepares each one (`init_lapw -b`, `x lapw0`,
`x lapw1`); case.in2 is switched to FOR, and both programs read the same eigenvectors, the same non-spherical
potential (case.vns) and the same radial integrals of it (case.nsh of the original's lapw1).

Required:
  case.scf2    every line but :FVA and :FSU byte for byte; the lines :FVA and :FSU of the same atoms in the same
               places, their numbers (mRy/bohr) within TOLERANCE of the largest force component of the case, or
               within 1e-9 mRy/bohr where all forces vanish: the original adds the plane waves with ZGEMM/DGEMM,
               whose order of summation is not defined (D-021), and the surface term passes through Fourier
               transforms (D-019)
  case.weight  byte for byte
Second part, the mixer: `x lcore` and `x mixer` of the original add the parts to the total force; `wienx mixer` reads
the same record (case.scf put together as run_lapw does) and the same densities. The lines :FOR (local coordinates),
:FGL (axes of the lattice) and :FCHECK (sum over the cell) must be the same lines, marked as total forces, with
numbers within 2 units of the last digit printed.
Third part, the whole of WienX: `wienx lapw1` writes vectors and case.nsh itself and `wienx lapw2` reads them; the
forces must agree with the original's within 1e-6 of the largest component (eigenvectors of two diagonalisations).

JOBS in the environment: cases at the same time (3); each program runs with 2 threads.
"""
import os, shutil, sys
from concurrent.futures import ThreadPoolExecutor
import compare_lapwso as so

work, new, sh, ds = so.work, so.new, so.sh, so.ds
TOLERANCE = 1e-9
u, zb, yu = 0.305, 0.234, 0.1025
CRYSTALS = {
    # forces along free coordinates
    "rutile": ds.CRYSTALS["rutile"], "bi_a7": ds.CRYSTALS["bi_a7"], "u_alpha": ds.CRYSTALS["u_alpha"], "zno_wz": ds.CRYSTALS["zno_wz"],
    "cu_o_cxz": ds.CRYSTALS["cu_o_cxz"], "tric": ds.CRYSTALS["tric"],
    # a displaced atom in a simple cell: large forces
    "si_shift": ("F", (10.26, 10.26, 10.26, 90, 90, 90), [("Si", 14, 2.0, 1e-4, [(.13, .13, .13)]), ("Ge", 32, 2.0, 5e-5, [(-.10, -.10, -.10)])]),
    "tio_tet": ("P", (7.4, 7.4, 7.9, 90, 90, 90), [("Ti", 22, 1.9, 5e-5, [(0, 0, .03)]), ("O", 8, 1.6, 1e-4, [(.5, .5, .47)])]),
    "feco_p": ("P", (5.3, 5.3, 5.5, 90, 90, 90), [("Fe", 26, 2.1, 5e-5, [(0, 0, 0)]), ("Co", 27, 2.1, 5e-5, [(.5, .5, .46)])]),
    # no force by symmetry: the lines are written all the same
    "mg_hcp": ds.CRYSTALS["mg_hcp"], "nacl": ds.CRYSTALS["nacl"],
}
POLARIZED = {"feco_p_sp": "feco_p", "rutile_sp": "rutile", "tric_sp": "tric"}

def forces(text):
    """The lines :FVA and :FSU: (label, numbers), and the text without them."""
    found, rest = [], []
    for line in text.splitlines():
        if line.startswith((":FVA", ":FSU")): found.append((line[:17], [float(x) for x in line[17:].split()]))
        else: rest.append(line)
    return found, "\n".join(rest)

def difference(theirs, ours):
    if [f[0] for f in theirs] != [f[0] for f in ours]: return None, 0.0
    largest = max([abs(x) for _, v in theirs for x in v] or [0.0])
    worst = max([abs(a - b) for (_, v), (_, w) in zip(theirs, ours) for a, b in zip(v, w)] or [0.0])
    return worst, largest

def case(name):
    polarized = name in POLARIZED
    crystal = CRYSTALS[POLARIZED.get(name, name)]
    c = "c"; top = f"{work}/{name}"; d = f"{top}/{c}"; shutil.rmtree(top, ignore_errors=True); os.makedirs(d)
    open(f"{d}/c.struct", "w").write(ds.struct(name, *crystal))
    sp = "-sp" if polarized else ""
    code, out = sh(f"init_lapw -b {sp} -numk 40 -rkmax 5.5 > init.log 2>&1 && x lapw0 > lapw0.log 2>&1", d)
    if code or not os.path.exists(f"{d}/c.vsp{'up' if polarized else ''}"): return name, ["the original could not prepare the case"], {}
    complex_ = "-c" if os.path.exists(f"{d}/{c}.in1c") else ""
    in2 = f"{d}/{c}.in2{'c' if complex_ else ''}"
    text = open(in2).read()
    if not text.startswith("TOT"): return name, ["case.in2 does not start with TOT"], {}
    open(in2, "w").write("FOR" + text[3:])
    spins = ["up", "dn"] if polarized else [""]
    bad, seen = [], {"lines": 0, "worst": 0.0, "largest": 0.0, "own": 0.0, "complex": bool(complex_), "zero": True}
    reference = {}
    for s in spins:
        flag = f"-{s}" if s else ""
        code, out = sh(f"x lapw1 {complex_} {flag}", d)
        if code or "LAPW1 END" not in out: return name, [f"lapw1 of the original: {out.strip()[-150:]}"], {}
    # x lapw2 writes a new Fermi energy into case.in1, to which the linearization energies refer: the copy is for
    # the second part
    in1 = f"{d}/{c}.in1{'c' if complex_ else ''}"; shutil.copy(in1, f"{d}/in1.before")
    for s in spins:
        flag = f"-{s}" if s else ""
        code, out = sh(f"x lapw2 {complex_} {flag}", d)
        if code or "LAPW2 END" not in out: return name, [f"lapw2 of the original: {out.strip()[-150:]}"], {}
        for f in (f"scf2{s}", f"weight{s}"): shutil.move(f"{d}/{c}.{f}", f"{d}/ref.{f}")
        code, out = sh(f"{new} lapw2 {c} {complex_} {flag}", d)
        if code and "QTL-B" not in out: bad.append(f"wienx lapw2 {flag}: {out.strip()[-300:]}"); continue
        theirs, rest = forces(open(f"{d}/ref.scf2{s}").read()); ours, mine = forces(open(f"{d}/{c}.scf2{s}").read())
        reference[s] = theirs
        if rest != mine: bad.append(f"case.scf2{s}: the lines other than the forces are not those of the original")
        if open(f"{d}/{c}.weight{s}").read() != open(f"{d}/ref.weight{s}").read(): bad.append(f"case.weight{s} is not the file of the original")
        if not any(f[0].startswith(":FVA") for f in theirs): bad.append(f"the original wrote no :FVA {flag}")
        worst, largest = difference(theirs, ours)
        if worst is None: bad.append(f"case.scf2{s}: not the same lines :FVA and :FSU"); continue
        seen["lines"] += len(theirs); seen["largest"] = max(seen["largest"], largest)
        scale = max(largest, 1.0)
        seen["worst"] = max(seen["worst"], worst / scale)
        if any(abs(x) > 1e-6 for label, v in theirs if label.startswith(":FVA") for x in v): seen["zero"] = False
        if worst > TOLERANCE * scale: bad.append(f"forces {flag}: differ by {worst:.3e} mRy/bohr (largest component {largest:.4f})")
    # the mixer: total forces from the same record
    if not bad:
        for s in spins:
            flag = f"-{s}" if s else ""
            code, out = sh(f"x lcore {flag}", d)
            if code or "CORE  END" not in out: bad.append(f"lcore of the original: {out.strip()[-150:]}")
        parts = ["scf0"] + [f"scf1{s}" for s in spins] + [f"scf2{s}" for s in spins] + [f"scfc{s}" for s in spins]
        for s in spins: shutil.copy(f"{d}/ref.scf2{s}", f"{d}/{c}.scf2{s}")
        open(f"{d}/{c}.scf", "w").write("".join(open(f"{d}/{c}.{e}").read() for e in parts))
        kept = [f for f in ("clmsum", "clmup", "clmdn", "struct") if os.path.exists(f"{d}/{c}.{f}")]
        for f in kept: shutil.copy(f"{d}/{c}.{f}", f"{d}/before.{f}")
        code, out = sh("x mixer", d)
        if code or "MIXER END" not in out: bad.append(f"mixer of the original: {out.strip()[-150:]}")
        else:
            shutil.move(f"{d}/{c}.scfm", f"{d}/ref.scfm")
            for f in kept: shutil.copy(f"{d}/before.{f}", f"{d}/{c}.{f}")
            for f in os.listdir(d):
                if f.startswith(f"{c}.broyd"): os.remove(f"{d}/{f}")
            code, out = sh(f"{new} mixer {c}", d)
            if code: bad.append(f"wienx mixer: {out.strip()[-300:]}")
            else:
                pick = lambda text: [l for l in text.splitlines() if l.startswith((":FOR", ":FGL", ":FCHECK"))]
                theirs, ours = pick(open(f"{d}/ref.scfm").read()), pick(open(f"{d}/{c}.scfm").read())
                words = lambda l: [w for w in l[17:].split() if not w.replace(".", "").replace("-", "").replace("E", "").replace("+", "").isdigit()]
                numbers = lambda l: [float(w) for w in l[17:].split() if w.replace(".", "").replace("-", "").replace("E", "").replace("+", "").isdigit()]
                if len(theirs) != len(ours) or any(a[:17] != b[:17] or words(a) != words(b) for a, b in zip(theirs, ours)):
                    bad.append("case.scfm: not the same lines :FOR, :FGL and :FCHECK")
                elif theirs and not any("total forces" in l for l in theirs): bad.append("the mixer of the original printed no total forces")
                else:
                    seen["mixer"] = len(theirs)
                    for a, b in zip(theirs, ours):
                        unit = 2e-9 if a.startswith((":FGL", ":FCHECK")) else 2e-6
                        if any(abs(x - y) > unit for x, y in zip(numbers(a), numbers(b))): bad.append(f"case.scfm: {b.strip()}  is not  {a.strip()}")
            for f in kept: shutil.copy(f"{d}/before.{f}", f"{d}/{c}.{f}")
    # the whole of WienX: its own vectors and its own case.nsh
    if not bad:
        shutil.copy(f"{d}/in1.before", in1)
        for s in spins:
            flag = f"-{s}" if s else ""
            code, out = sh(f"{new} lapw1 {c} {complex_} {flag} && {new} lapw2 {c} {complex_} {flag}", d)
            if code and "QTL-B" not in out: bad.append(f"wienx lapw1 and lapw2 {flag}: {out.strip()[-300:]}"); continue
            ours, _ = forces(open(f"{d}/{c}.scf2{s}").read())
            worst, largest = difference(reference[s], ours)
            if worst is None: bad.append(f"own vectors {flag}: not the same lines :FVA and :FSU"); continue
            scale = max(largest, 1.0)
            seen["own"] = max(seen["own"], worst / scale)
            if worst > 1e-6 * scale: bad.append(f"own vectors {flag}: forces differ by {worst:.3e} mRy/bohr (largest component {largest:.4f})")
    if not bad and "-keep" not in sys.argv: shutil.rmtree(top)
    return name, bad, seen

def main():
    names = [a for a in sys.argv[2:] if not a.startswith("-")] or list(CRYSTALS) + list(POLARIZED)
    lines = failed = complex_ = zero = mixed = 0; worst = own = 0.0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, bad, seen in pool.map(case, names):
            lines += seen.get("lines", 0); mixed += seen.get("mixer", 0); complex_ += seen.get("complex", False); zero += seen.get("zero", False) and not bad
            worst = max(worst, seen.get("worst", 0.0)); own = max(own, seen.get("own", 0.0))
            print(f"{name:<12} {'ok' if not bad else 'DIFFERENT'}  {seen.get('lines', 0):3d} lines, largest component {seen.get('largest', 0.0):12.4f} mRy/bohr, "
                  f"same vectors {seen.get('worst', 0.0):.1e}, own vectors {seen.get('own', 0.0):.1e}" + (" (complex)" if seen.get("complex") else ""), flush=True)
            for b in bad: print("    " + b)
            failed += bool(bad)
    print(f"\n{len(names)} cases ({complex_} without inversion, {zero} without a force by symmetry), {failed} with differences; {lines} lines :FVA and :FSU: "
          f"on the vectors of the original within {worst:.1e} of the largest force component of their case (at least 1 mRy/bohr), with the vectors and "
          f"case.nsh of wienx lapw1 within {own:.1e}; the other lines of case.scf2 and case.weight byte for byte. "
          f"Mixer: {mixed} lines :FOR, :FGL and :FCHECK of total forces the same within two units of their last digit")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
