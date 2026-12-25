#!/usr/bin/env python3
"""Compare `wienx init` with init_lapw of WIEN2k 24.1 in its batch mode.

usage: compare_init.py WORKDIR [FILTER]

Cases: the example struct files of WIEN2k, the reference cases si and gaas, the crystals of compare_dstart.py
and every fourth synthetic structure of make_structs.py. Each case starts from the struct file alone, in two
directories; the options rotate through OPTIONS. All files that the initialisation leaves for the cycle must be
identical byte for byte: case.struct, struct_nn, inst, in0, in1(c), in2(c), inc, inm, klist, kgen, clmsum (with
-sp also clmup and clmdn), the
templates in0_std, in1_st, in2_st, and the file .lcore must exist in both or in neither. One kind of difference
is counted apart: in the struct files a translation of a symmetry operation that is zero can carry the other
sign (-0.00000000), which follows the order of the arithmetic in the original's latsym.f.

Where init_lapw stops, `wienx init` must refuse as well; such cases are listed. init_lapw counts as stopped if
its exit status is not zero, if its day file lacks the line of the end, or if it leaves an empty case.clmsum
(with an atom whose name does not begin with an element symbol alone in two columns it runs to the end and
reports success).

With SETRMT=1 in the environment both sides first set the sphere radii (setrmt_lapw, `wienx setrmt`) and take
the file with the new radii as the struct file: the chain of a calculation that starts without radii.

With SGROUP=1 the chain of a calculation that starts from a structure without known symmetry: every struct
file is first written anew by `wienx struct expand -elements` (lattice P or H, every atom on its own, named
by its element, sphere radii 2.0), then both sides run sgroup (the original built by
build_sgroup_reference.sh; `wienx sgroup`) and take its struct file, then setrmt as with SETRMT=1.

The original runs with one change: its dstart is the copy of compare_dstart.py in which tau_mode is defined
(defect D-18), because the plane-wave part of its starting density is otherwise not the same in every run.
init_lapw also runs sgroup, which only reports in batch mode; `wienx init` has no such step.
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds

work, here, ref, new = ds.work, ds.here, ds.ref, ds.new
FIRST_SYMMETRY = bool(os.environ.get("SGROUP"))
FIRST_RADII = bool(os.environ.get("SETRMT")) or FIRST_SYMMETRY
SGROUP = os.environ.get("SGROUP_REF", f"{here}/../.reference/sgroup_O0/sgroup")
only = sys.argv[2] if len(sys.argv) > 2 else ""
OPTIONS = [[], ["-prec", "0"], ["-numk", "200", "-rkmax", "6"], ["-prec", "1n"], ["-vxc", "5", "-ecut", "-8"],
           ["-numk", "0", "4", "4", "4", "-fftfac", "3", "-lvns", "4"],
           ["-fermit", "0.004", "-mix", "0.10", "-gmax", "14", "-nokshift"], ["-prec", "0n", "-lmax", "12", "-autofft"],
           ["-numk", "-1", "0.25", "-fermits", "0.002", "-fft", "40", "40", "40"], ["-sp"], ["-sp", "-prec", "0", "-numk", "300"]]
# PREC=1 in the environment: the precisions 2 and 3 instead (spheres set back to 2.35 bohr, core limit lowered
# until no core charge leaks, HDLOs, denser meshes). JOBS: cases at the same time (8); CAP_MIB: address space
# that one program may take, for a machine that is shared.
if os.environ.get("PREC"):
    OPTIONS = [["-prec", "2"], ["-prec", "3"], ["-prec", "2n", "-sp"], ["-prec", "3n", "-nohdlo", "-numk", "100"],
               ["-prec", "2", "-ecut", "-8", "-numk", "200"]]
# RED=1 in the environment: with the sphere radii of setrmt first (-red, as a reduction or as a list of radii).
if os.environ.get("RED"):
    OPTIONS = [["-red", "0"], ["-red", "3"], ["-red", "5", "-prec", "0"], ["-red", "Fe:1.9,O:1.5,Si:2.0,C:1.2,H:0.6"],
               ["-red", "10", "-sp", "-numk", "100"], ["-red", "2", "-prec", "2"]]
CAP = int(os.environ.get("CAP_MIB", "0")) << 20
def capped():
    if CAP:
        import resource
        resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))
# Cases in which the two programs differ because of a defect of the original symmetry program that WienX does
# not repeat (docs/NUMERICAL_ALGORITHMS.md, defects of SRC_symmetry): local axes of sites with the point group
# -3 or -3m along [1 -1 -1] (dirdef.f), and structures on which the original stops (class.f, group 622).
EXPLAINED = {"gc57_6": "local axes of a site -3 along [1 -1 -1]", "gc87_12": "local axes of a site -3m along [1 -1 -1]",
             "x_crb2": "the original symmetry stops (group 622)", "x_cr2o3": "the original symmetry stops"}
FILES = ["struct_nn", "struct", "inst", "in0", "in1", "in1c", "in2", "in2c", "inc", "inm", "inq", "klist", "kgen", "clmsum", "clmup", "clmdn",
         "in0_std", "in1_st", "in2_st", "struct_orig", "struct_init"]

def overlay(dstart):
    """WIENROOT of the reference with the dstart that has tau_mode defined."""
    d = f"{work}/wienroot_init"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    for f in os.listdir(f"{ref}/wienroot"):
        if f != "dstart": os.symlink(f"{ref}/wienroot/{f}", f"{d}/{f}")
    shutil.copy(dstart, f"{d}/dstart")
    return d

def sources():
    out = {}
    examples = os.path.realpath(f"{here}/../../wien2k-src/example_struct_files")
    for f in sorted(os.listdir(examples)):
        if f.endswith(".struct"): out["x_" + f[:-7].lower()] = open(f"{examples}/{f}", encoding="latin-1").read()
    for base in ("si", "gaas"): out[base] = open(f"{here}/reference/{base}/{base}.struct").read()
    for name, crystal in ds.CRYSTALS.items(): out[name] = ds.struct(name, *crystal)
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    for f in sorted(os.listdir(f"{work}/structs"))[::4]: out[f[:-7]] = open(f"{work}/structs/{f}").read()
    return {k: v for k, v in out.items() if only in k}

def unsigned(text):
    """A struct file without the sign of translations that are zero (the lines of its symmetry operations)."""
    head, mark, tail = text.partition(b"NUMBER OF SYMMETRY OPERATIONS")
    return head + mark + tail.replace(b"-0.00000000", b" 0.00000000")

def case(arg):
    n, (job, text), root = arg
    options = OPTIONS[n % len(OPTIONS)]
    top = f"{work}/init_{job}"; shutil.rmtree(top, ignore_errors=True)
    o, w = f"{top}/o/c", f"{top}/w/c"
    for d in (o, w):
        os.makedirs(d); open(f"{d}/c.struct", "w", encoding="latin-1").write(text)
    env = dict(os.environ, WIENROOT=root, PATH=f"{root}:" + os.environ["PATH"], SCRATCH="./", EDITOR="cat", OMP_NUM_THREADS="1")
    if FIRST_SYMMETRY:
        e = subprocess.run([new, "struct", "expand", "c.struct", "-elements"], cwd=w, capture_output=True)
        if e.returncode: shutil.rmtree(top); return f"{job}", "skipped", "cannot be written atom by atom"
        for d in (o, w): open(f"{d}/c.struct", "wb").write(e.stdout)
        # as by hand: x sgroup; cp case.struct_sgroup case.struct
        subprocess.run([SGROUP, "-wi", "c.struct", "-wo", "c.struct_sgroup", "-set-TOL=0.00001"], cwd=o, capture_output=True, timeout=300)
        subprocess.run([new, "sgroup", "c"], cwd=w, capture_output=True, timeout=300)
        for d in (o, w):
            if os.path.exists(f"{d}/c.struct_sgroup"): shutil.copy(f"{d}/c.struct_sgroup", f"{d}/c.struct")
    if FIRST_RADII:
        # as by hand before the initialisation: setrmt_lapw case; cp case.struct_setrmt case.struct
        subprocess.run(["setrmt_lapw", "c"], cwd=o, env=env, capture_output=True, timeout=300)
        subprocess.run([new, "setrmt", "c"], cwd=w, capture_output=True, timeout=300)
        for d in (o, w):
            if os.path.exists(f"{d}/c.struct_setrmt"): shutil.copy(f"{d}/c.struct_setrmt", f"{d}/c.struct")
    try:
        r = subprocess.run(["init_lapw", "-b", *options], cwd=o, env=env, capture_output=True, text=True, timeout=900, errors="replace",
                           preexec_fn=capped)
        theirs, said = r.returncode, (r.stdout + r.stderr)
        # the script can end with status 0 after an error of the shell; then it has not reached its end
        day = f"{o}/c.dayfile"
        if not theirs and not (os.path.exists(day) and "init_lapw finished" in open(day, errors="replace").read()): theirs = 99
        # nor has it succeeded if it leaves no density (an atom that instgen_lapw does not know: the script goes on)
        if not theirs and not (os.path.exists(f"{o}/c.clmsum") and os.path.getsize(f"{o}/c.clmsum")): theirs = 98
    except subprocess.TimeoutExpired:
        theirs, said = -1, "no end within 15 minutes"
    try:
        q = subprocess.run([new, "init", "c", *options], cwd=w, capture_output=True, text=True, errors="replace", timeout=900,
                           preexec_fn=capped)
    except subprocess.TimeoutExpired:
        q = subprocess.CompletedProcess([], -1, "", "no end within 15 minutes")
    tag = f"{job} {' '.join(options)}".strip()
    if theirs or q.returncode:
        why = (q.stderr.strip() or q.stdout.strip()).splitlines()[-1:] or [""]
        last = [l for l in said.strip().splitlines() if l.strip()][-1:] or [""]
        kind = "stopped" if theirs and q.returncode else "explained" if job in EXPLAINED else "DIFFERENT END"
        return tag, kind, f"original: status {theirs}, {last[0][:90]!r}; wienx: status {q.returncode}, {why[0][:160]!r}"
    bad, zeros = [], 0
    for e in FILES:
        a, b = f"{o}/c.{e}", f"{w}/c.{e}"
        if os.path.exists(a) != os.path.exists(b): bad.append(f"c.{e} only in {'the original' if os.path.exists(a) else 'wienx'}")
        elif os.path.exists(a) and open(a, "rb").read() != open(b, "rb").read():
            if e.startswith("struct") and unsigned(open(a, "rb").read()) == unsigned(open(b, "rb").read()):
                zeros += 1; continue
            u, v = open(a, errors="replace").read().splitlines(), open(b, errors="replace").read().splitlines()
            first = next(((i + 1, p, q) for i, (p, q) in enumerate(zip(u, v)) if p != q), (min(len(u), len(v)) + 1, "", ""))
            bad.append(f"c.{e} differs in {sum(p != q for p, q in zip(u, v))} of {len(u)}/{len(v)} lines, first {first}")
    if os.path.exists(f"{o}/.lcore") != os.path.exists(f"{w}/.lcore"): bad.append(".lcore in one only")
    if open(f"{o}/new_super.clmsum", "rb").read() != open(f"{w}/new_super.clmsum", "rb").read(): bad.append("new_super.clmsum differs")
    if bad: return tag, "explained" if job in EXPLAINED else "DIFFERENT", "; ".join(bad)[:900]
    size = sum(open(f"{w}/c.{e}", errors="replace").read().count("\n") for e in FILES if os.path.exists(f"{w}/c.{e}"))
    complex_, lcore = os.path.exists(f"{w}/c.in1c"), os.path.exists(f"{w}/.lcore")
    if not os.environ.get("KEEP"): shutil.rmtree(top)
    return tag, "identical", (size, complex_, lcore, int(zeros > 0))

def main():
    root = overlay(ds.build())
    todo = sources()
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "8"))) as pool:
        results = list(pool.map(case, [(n, item, root) for n, item in enumerate(todo.items())]))
    good = [r for r in results if r[1] == "identical"]
    stopped = [r for r in results if r[1] == "stopped"]
    explained = [r for r in results if r[1] == "explained"]
    skipped = [r for r in results if r[1] == "skipped"]
    results = [r for r in results if r[1] != "skipped"]
    if skipped: print(f"  not used ({len(skipped)}; {skipped[0][2]}): " + " ".join(r[0] for r in skipped))
    for tag, kind, what in results:
        if kind not in ("identical", "stopped", "explained"): print(f"  {kind}: {tag}: {what}")
    for tag, kind, what in explained: print(f"  defect of the original ({EXPLAINED[tag.split()[0]]}): {tag}: {what[:200]}")
    for tag, kind, what in stopped: print(f"  both stop: {tag}: {what}")
    print(f"init: {len(good)} of {len(results)} cases identical to init_lapw in all files "
          f"({sum(g[2][0] for g in good)} lines; {sum(g[2][1] for g in good)} without inversion, {sum(g[2][2] for g in good)} with .lcore; "
          f"in {sum(g[2][3] for g in good)} of them the struct files differ in the sign of translations that are zero); "
          f"{len(stopped)} stopped by both; {len(explained)} differ by a recorded defect of the original; "
          f"{len(results) - len(good) - len(stopped) - len(explained)} different")

if __name__ == "__main__":
    main()
