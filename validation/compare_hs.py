#!/usr/bin/env python3
"""Compare the Hamiltonian and overlap matrices of lapw1 with the original: compare_hs.py WORKDIR [NAME-FILTER]

Cases, potentials, k-points and variants of case.in1 as in compare_coors.py. The original is run unchanged except
that unit 12 is added to its def file, which makes it write both matrices of every k-point before it diagonalizes
them. Further variants: +c uses the complex version (lapw1c) although the structure has inversion symmetry, as
WIEN2k itself never does; +nohns leaves out the non-spherical matrix elements (unit 97 in the def file), which
isolates HAMILT.
R-MT*K-MAX is lowered where needed so that no matrix is much larger than LARGEST.

Structures without inversion symmetry use the complex version.

Two references. The first is the instrumented original of the other lapw1 comparisons with the "omp simd"
directives of hamilt.F removed: with them the compiler calls vector versions of sine and cosine, which differ from
the scalar functions in the last digits and from one vector width to the next (as in D-017). Against it the overlap
and, with +nohns, the Hamiltonian must be identical bit for bit: they are set up by plain loops. The
non-spherical part is accumulated by BLAS routines whose order of summation is not defined, so the full
Hamiltonian is compared with a tolerance: every element within TOLERANCE times the largest element of the matrix
(decision D-021). The second reference is the untouched build of the original in .reference; both matrices must
agree with it within SECOND, and the cases that do not reach TOLERANCE are listed: with a second-derivative local
orbital and a nearly singular overlap the two builds of the original differ from each other by up to 1e-9.

+lo adds local orbitals at an arbitrary energy and +helo at a high one. Many of the +lo variants give an overlap
that is not positive definite: the original then stops in the Cholesky factorization, after it has written the
matrices of that k-point, and the matrices written up to there are compared.
"""
import os, shutil, struct, subprocess, sys
from array import array
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_atpar as ap
import compare_coors as cc

work, here, new = ds.work, ds.here, ds.new
dump = f"{os.path.dirname(new)}/examples/dump_hs"
only = sys.argv[2] if len(sys.argv) > 2 else ""
TOLERANCE = 1e-13
# The untouched original against the port. The two builds of the original differ from each other by more than
# TOLERANCE where a second-derivative local orbital makes the overlap nearly singular (vector sine and cosine,
# then cancellation); such cases are listed.
SECOND = 1e-8
LARGEST = 700

def records(path):
    data = open(path, "rb").read(); at = 0; out = []
    while at < len(data):
        n = struct.unpack_from("<i", data, at)[0]
        out.append(data[at + 4:at + 4 + n]); at += n + 8
    return out

def inversion(path):
    """True if the struct file lists the inversion without a translation."""
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if "NUMBER OF SYMMETRY OPERATIONS" in l)
    for k in range(int(lines[i].split()[0])):
        rows = lines[i + 1 + 4 * k:i + 4 + 4 * k]
        m = [[int(r[0:2]), int(r[2:4]), int(r[4:6])] for r in rows]; t = [float(r[6:17]) for r in rows]
        if m == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]] and all(abs(x) < 1e-5 for x in t): return True
    return False

def build():
    exe = cc.build()
    d = os.path.dirname(exe)
    p = f"{d}/hamilt.F"; src = open(p).read().split("\n")
    if os.path.islink(p): raise SystemExit("hamilt.F is a link")
    if any("!$omp simd" in l for l in src):
        os.chmod(p, 0o644); open(p, "w").write("\n".join(l for l in src if "!$omp simd" not in l))
        for f in ("lapw1", "lapw1c"):
            if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
        for target in ("real", "complex"): os.remove(f"{d}/charge.sequential.{target}")
        ap.build()
    return exe

def cholesky_failed(d):
    """True if the original has stopped because the overlap matrix is not positive definite."""
    p = f"{d}/lapw1.error"
    return os.path.exists(p) and "Cholesky INFO" in open(p).read()

def whole_matrices(a, b):
    """Number of records that make up the complete matrices both lists have."""
    at = 0
    while at < min(len(a), len(b)):
        size = struct.unpack("<i", a[at])[0]
        if at + 1 + 2 * size > min(len(a), len(b)): break
        at += 1 + 2 * size
    return at

def compare(a, b):
    """Statistics of overlap and Hamiltonian: numbers, different numbers, largest difference, largest element,
    largest difference relative to the largest element of its matrix."""
    if [len(x) for x in a] != [len(x) for x in b]:
        return f"records differ: original {len(a)} records, sizes {[len(x) for x in a[:3]]}, ours {len(b)}, {[len(x) for x in b[:3]]}"
    at = 0; stats = {"s": [0, 0, 0.0, 0.0, 0.0], "h": [0, 0, 0.0, 0.0, 0.0]}
    while at < len(a):
        size = struct.unpack("<i", a[at])[0]
        if a[at] != b[at]: return "sizes of the matrices differ"
        for which, lo in (("s", at + 1), ("h", at + 1 + size)):
            x = array("d"); y = array("d")
            for r in range(lo, lo + size): x.frombytes(a[r]); y.frombytes(b[r])
            st = stats[which]; st[0] += len(x)
            scale = max(map(abs, x))
            if x != y:
                diff = [abs(p - q) for p, q in zip(x, y)]
                st[1] += sum(1 for v in diff if v != 0.0)
                st[2] = max(st[2], max(diff))
                st[4] = max(st[4], max(diff) / scale)
            st[3] = max(st[3], scale)
        at += 1 + 2 * size
    return stats

def case(arg):
    n, job = arg
    options = job.split("+")[1:]
    problem = ds.prepare(job, n)
    d = f"{work}/{job}/in"
    if problem: return job, problem
    ap.variant(d, options)
    for o in options:
        if o.startswith("rk"):
            in1 = open(f"{d}/a.in1").read().splitlines(); in1[1] = f"{float(o[2:]):6.2f}" + in1[1][6:]
            ds.put(d, "a.in1", "\n".join(in1) + "\n")
    problem = ap.potential(d)
    if problem: return job, problem
    complex_ = "c" in options or not inversion(f"{d}/a.struct")
    nohns = "nohns" in options
    ds.put(d, "a.klist", "".join(f"{name:<10}{a:10d}{b:10d}{c:10d}{div:10d}{1.0:5.1f}\n" for name, a, b, c, div in cc.KPOINTS) + "END\n")
    # Keep the matrices small: lower R-MT*K-MAX until the first k-point has at most LARGEST plane waves.
    for attempt in range(6):
        r = subprocess.run([cc.dump, "a"], cwd=d, env=ds.env, capture_output=True, text=True)
        nv = next((int(l.split()[1]) for l in r.stdout.splitlines() if l.startswith("K ")), 0)
        if nv <= LARGEST: break
        in1 = open(f"{d}/a.in1").read().splitlines()
        in1[1] = f"{max(float(in1[1][:6]) * (0.9 * LARGEST / nv) ** (1 / 3), 1.0):6.2f}" + in1[1][6:]
        ds.put(d, "a.in1", "\n".join(in1) + "\n")
    units = ap.UNITS + [(12, "ham", "unknown", "unformatted", 0)] + [(97, "nohns", "unknown", "formatted", 0)] * nohns
    ds.put(d, "lapw1.def", "".join(f"{u:2d},'a.{e}','{s}','{f}',{r}\n" for u, e, s, f, r in units))
    r1 = subprocess.run([f"{work}/dump_lapw1/SRC_lapw1/lapw1" + "c" * complex_, "lapw1.def"], cwd=d, env=ds.env, capture_output=True, text=True)
    r2 = subprocess.run([dump, "a", "ours.ham"] + ["complex"] * complex_ + ["nohns"] * nohns, cwd=d, env=ds.env, capture_output=True, text=True)
    done = "LAPW1 END" in r1.stdout + r1.stderr
    # An overlap that is not positive definite stops the original in the Cholesky factorization, after it has
    # written the matrices of that k-point: those are compared.
    partial = not done and cholesky_failed(d) and not r2.returncode
    done = done or partial
    if not done and r2.returncode:
        overlap = "NN - Error" in r1.stdout + r1.stderr and "overlapping spheres" in r2.stderr
        return job, None, ("overlapping spheres, refused by both" if overlap else "refused by both: " + r2.stderr.strip()[-120:])
    if not done: return job, f"original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode: return job, f"new: {r2.stderr.strip()[-250:]}"
    ours = records(f"{d}/ours.ham")
    theirs = records(f"{d}/a.ham")
    if partial:
        if not theirs: return job, "the original stopped without writing a matrix"
        ours = ours[:len(theirs)]
    stats = compare(theirs, ours)
    if isinstance(stats, str): return job, stats
    s, h = stats["s"], stats["h"]
    if s[1]: return job, f"overlap: {s[1]} of {s[0]} numbers differ, largest difference {s[2]:.1e} (largest element {s[3]:.1e})"
    if nohns and h[1]: return job, f"Hamiltonian without HNS: {h[1]} of {h[0]} numbers differ, largest difference {h[2]:.1e} (largest element {h[3]:.1e})"
    if h[4] > TOLERANCE: return job, f"Hamiltonian: {h[1]} of {h[0]} numbers differ, largest difference {h[2]:.1e}, relative to the largest element {h[4]:.1e}"
    # The untouched original.
    os.rename(f"{d}/a.ham", f"{d}/instrumented.ham")
    r3 = subprocess.run([f"{ap.ref}/SRC_lapw1/lapw1" + "c" * complex_, "lapw1.def"], cwd=d, env=ds.env, capture_output=True, text=True)
    if "LAPW1 END" not in r3.stdout + r3.stderr and not (partial and cholesky_failed(d)):
        return job, f"untouched original: {(r3.stdout + r3.stderr).strip()[-200:]!r}"
    untouched = records(f"{d}/a.ham")
    if partial:
        # Where the overlap is close to singular the two builds of the original may stop at different k-points.
        common = whole_matrices(untouched, ours)
        if not common: return job, "untouched original: no complete matrix in common"
        untouched, ours = untouched[:common], ours[:common]
    plain = compare(untouched, ours)
    if isinstance(plain, str): return job, "untouched original: " + plain
    far = max(plain["s"][4], plain["h"][4])
    if far > SECOND: return job, f"untouched original: overlap differs by {plain['s'][4]:.1e}, Hamiltonian by {plain['h'][4]:.1e} of the largest element"
    shutil.rmtree(f"{work}/{job}")
    return job, None, (s[0], h[0], h[1], h[4], complex_, far, partial, job)

def main():
    build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    crystals = list(ds.CRYSTALS)
    jobs = ["si", "si+c", "si+nohns", "gaas", "gaas+nohns", *crystals, *[c + "+lo" for c in crystals], *[c + "+helo" for c in crystals], *[c + "+lo+nohns" for c in crystals[::2]],
            *[c + "+lo+c" for c in crystals[1::2]], *[c + "+lo+rk5.5" for c in crystals[::3]], *[c + "+hdlo+lo" for c in crystals[1::3]],
            *[c + "+hdlo+lo+nohns" for c in crystals[2::3]], *low[::3], *[s + "+lo" for s in low[1::4]], *[s + "+lo+nohns" for s in low[2::6]],
            *groups[::8], *[g + "+lo" for g in groups[3::12]]]
    jobs = [j for j in jobs if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(jobs)):
            if result[1]: failures.append(result[:2])
            elif isinstance(result[2], str): refused.append((result[0], result[2]))
            else: good.append(result[2])
    exact = sum(1 for g in good if g[2] == 0)
    print(f"matrices of lapw1: {len(good)} of {len(jobs) - len(refused)} cases agree with the original, {sum(1 for g in good if g[4])} of them complex")
    print(f"  overlap: {sum(g[0] for g in good)} numbers identical; Hamiltonian: {sum(g[1] for g in good)} numbers, {exact} cases identical, "
          f"{sum(g[2] for g in good)} numbers differ, at most {max((g[3] for g in good), default=0):.1e} of the largest element")
    usual = [g[5] for g in good if g[5] <= TOLERANCE]; loose = [(g[7], g[5]) for g in good if g[5] > TOLERANCE]
    print(f"  untouched original: both matrices within {max(usual, default=0):.1e} of the largest element in {len(usual)} cases"
          + (", and " + ", ".join(f"{v:.1e} in {j}" for j, v in loose) if loose else ""))
    print(f"  {sum(1 for g in good if g[6])} cases with an overlap that is not positive definite: the original stops there, matrices up to that k-point compared")
    for job, why in refused: print(f"  {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
