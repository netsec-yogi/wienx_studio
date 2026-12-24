#!/usr/bin/env python3
"""Compare `wienx lapw1` with the original lapw1/lapw1c: compare_lapw1.py WORKDIR [NAME-FILTER]

Cases, potentials, k-points and variants as in compare_hs.py (+c: complex version although the structure has
inversion symmetry; R-MT*K-MAX lowered so that no matrix is much larger than compare_hs.LARGEST). The reference is
the build of the original that the other lapw1 comparisons use, run on one thread: charge.f compiled without OpenMP
(D-017) and hamilt.F without its "omp simd" directives (D-021). The untouched build sums the radial integrals in
two lanes and calls vector sine and cosine, so its case.nsh and matrices differ in the last digits.

  case.nsh      identical byte for byte
  case.energy   same lines; linearization energies and k-points identical, eigenvalues within TOLERANCE
  case.scf1     same lines; numbers within 1.5e-7 (eigenvalues are printed with seven decimals)
  case.vector   same records: k-points, indices of the plane waves and number of eigenvalues identical,
                eigenvalues within TOLERANCE. Eigenvectors are compared in a form that does not depend on sign,
                phase or the choice of basis for degenerate eigenvalues: for every group of eigenvalues closer
                than GROUP, the sum of |coefficient|^2 over the group for each basis function, within VECTORS
                times the largest such sum of the group if that is above one (with a nearly singular overlap
                the coefficients are large).
                A group that is cut off by the upper end of the energy window is skipped.
                In addition the first three and the last vector of the first k-point, of both programs, must
                solve the eigenproblem of the matrices that dump_hs writes (compare_hs.py compares those with
                the original's): residual below RESIDUAL times the largest element of H. In the complex version
                the written vector z satisfies conj(H) conj(z) = e S conj(z), H being the Hermitian matrix of
                the triangle below the diagonal as lapw1 stores it and S that of the triangle above; a structure
                without inversion symmetry tells this apart from the other conventions.

Not compared, and listed with the reason: cases that both programs refuse (overlapping spheres, too few plane waves
for the local orbitals, an overlap that is not positive definite), and cases in which the overlap is singular to
rounding, recognised by a vector of the original with coefficients above SINGULAR.
"""
import os, shutil, struct, subprocess, sys
from array import array
from concurrent.futures import ThreadPoolExecutor
import compare_dstart as ds
import compare_atpar as ap
import compare_coors as cc
import compare_hs as hs

work, here, new = ds.work, ds.here, ds.new
only = sys.argv[2] if len(sys.argv) > 2 else ""
TOLERANCE = 1e-10
GROUP = 1e-6
VECTORS = 1e-7
RESIDUAL = 1e-10
# A vector of the original with coefficients above this belongs to the null space of an overlap that is positive
# definite only by rounding (some +lo variants). Its eigenvalue is arbitrary and the two solvers need not agree.
SINGULAR = 1e5

def first_matrices(path, complex_):
    """H (Hermitian matrix of the stored lower triangle) and S (of the upper one) of the first k-point."""
    r = hs.records(path); n = struct.unpack("<i", r[0])[0]
    H = [[0j] * n for _ in range(n)]; S = [[0j] * n for _ in range(n)]
    for i in range(n):
        x = array("d"); x.frombytes(r[1 + i])
        v = [complex(x[2 * j], x[2 * j + 1]) for j in range(i + 1)] if complex_ else [complex(t, 0) for t in x]
        for j in range(i + 1): S[j][i] = v[j]; S[i][j] = v[j].conjugate()
        x = array("d"); x.frombytes(r[1 + n + i])
        v = [complex(x[2 * j], x[2 * j + 1]) for j in range(n - i)] if complex_ else [complex(t, 0) for t in x]
        for j in range(i, n): H[j][i] = v[j - i]; H[i][j] = v[j - i].conjugate()
    return n, H, S

def residual(matrices, states):
    """Largest element of conj(H) conj(z) - e S conj(z) over some states, relative to the largest element of H."""
    n, H, S = matrices; worst = 0.0
    scale = max(abs(v) for row in H for v in row)
    for e, z in states[:3] + states[-1:]:
        if len(z) != n: return float("inf")
        c = [t.conjugate() for t in z]
        for i in range(n):
            h = sum(a.conjugate() * b for a, b in zip(H[i], c)); o = sum(a * b for a, b in zip(S[i], c))
            worst = max(worst, abs(h - e * o))
    return worst / scale

def vector_file(path, complex_, atoms):
    """Header records, then per k-point (k and counts, indices, [(energy, coefficients)])."""
    r = hs.records(path); head = r[:2 * atoms]; at = 2 * atoms; points = []; first = []
    while at < len(r):
        n, ne = struct.unpack_from("<2i", r[at], 34)
        states = []
        for i in range(ne):
            e = struct.unpack_from("<d", r[at + 2 + 2 * i], 4)[0]
            z = array("d"); z.frombytes(r[at + 3 + 2 * i])
            if len(z) != n * (2 if complex_ else 1): raise ValueError("length of an eigenvector")
            w = [z[2 * j] ** 2 + z[2 * j + 1] ** 2 for j in range(n)] if complex_ else [x * x for x in z]
            states.append((e, w))
            if not points: first.append((e, [complex(z[2 * j], z[2 * j + 1]) for j in range(n)] if complex_ else [complex(x, 0) for x in z]))
        points.append((r[at], r[at + 1], states)); at += 2 + 2 * ne
    return head, points, first

def numbers(a, b, tol):
    """Compares two texts token by token; returns the largest difference of numbers or a message."""
    x, y = a.split("\n"), b.split("\n")
    if len(x) != len(y): return f"{len(x)} lines against {len(y)}"
    worst = 0.0
    for i, (p, q) in enumerate(zip(x, y)):
        if p == q: continue
        s, t = p.split(), q.split()
        if len(s) != len(t): return f"line {i + 1}: {p!r} against {q!r}"
        for u, v in zip(s, t):
            if u == v: continue
            try: d = abs(float(u) - float(v))
            except ValueError: return f"line {i + 1}: {p!r} against {q!r}"
            worst = max(worst, d)
            if d > tol: return f"line {i + 1}: {u} against {v}"
    return worst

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
    complex_ = "c" in options or not hs.inversion(f"{d}/a.struct")
    ds.put(d, "a.klist", "".join(f"{name:<10}{a:10d}{b:10d}{c:10d}{div:10d}{1.0:5.1f}\n" for name, a, b, c, div in cc.KPOINTS) + "END\n")
    for attempt in range(6):
        r = subprocess.run([cc.dump, "a"], cwd=d, env=ds.env, capture_output=True, text=True)
        nv = next((int(l.split()[1]) for l in r.stdout.splitlines() if l.startswith("K ")), 0)
        if nv <= hs.LARGEST: break
        in1 = open(f"{d}/a.in1").read().splitlines()
        in1[1] = f"{max(float(in1[1][:6]) * (0.9 * hs.LARGEST / nv) ** (1 / 3), 1.0):6.2f}" + in1[1][6:]
        ds.put(d, "a.in1", "\n".join(in1) + "\n")
    shutil.copy(f"{d}/a.in1", f"{d}/a.in1c")
    ds.put(d, "lapw1.def", "".join(f"{u:2d},'a.{e}','{s}','{f}',{r}\n" for u, e, s, f, r in ap.UNITS))
    r1 = subprocess.run([f"{work}/dump_lapw1/SRC_lapw1/lapw1" + "c" * complex_, "lapw1.def"], cwd=d, env=ds.env, capture_output=True, text=True)
    done = "LAPW1 END" in r1.stdout + r1.stderr
    theirs = {}
    for e in ("energy", "scf1", "nsh", "vector", "output1"):
        if os.path.exists(f"{d}/a.{e}"): os.rename(f"{d}/a.{e}", f"{d}/their.{e}")
    r2 = subprocess.run([new, "lapw1", "a"] + ["-c"] * complex_, cwd=d, env=ds.env, capture_output=True, text=True)
    if not done and hs.cholesky_failed(d) and "not positive definite" in r2.stderr:
        return job, None, "overlap not positive definite, refused by both"
    if not done and r2.returncode:
        overlap = "NN - Error" in r1.stdout + r1.stderr and "overlapping spheres" in r2.stderr
        return job, None, ("overlapping spheres, refused by both" if overlap else "refused by both: " + r2.stderr.strip()[-120:])
    if not done: return job, f"original: {(r1.stdout + r1.stderr).strip()[-200:]!r}"
    if r2.returncode: return job, f"new: {r2.stderr.strip()[-250:]}"
    if open(f"{d}/their.nsh", "rb").read() != open(f"{d}/a.nsh", "rb").read(): return job, "case.nsh differs"
    atoms = int(open(f"{d}/a.struct").read().splitlines()[1][27:30])
    try:
        head1, k1, first1 = vector_file(f"{d}/their.vector", complex_, atoms)
    except (ValueError, struct.error, IndexError) as e: return job, f"case.vector of the original: {e}"
    largest = max((max(w) for _, _, states in k1 for _, w in states), default=0.0)
    if largest > SINGULAR ** 2:
        return job, None, f"overlap singular to rounding: a vector of the original has coefficients of {largest ** 0.5:.0e}; not compared"
    energy = numbers(open(f"{d}/their.energy").read(), open(f"{d}/a.energy").read(), TOLERANCE)
    if isinstance(energy, str): return job, "case.energy: " + energy
    scf = numbers(open(f"{d}/their.scf1").read(), open(f"{d}/a.scf1").read(), 1.5e-7)
    if isinstance(scf, str): return job, "case.scf1: " + scf
    try:
        head2, k2, first2 = vector_file(f"{d}/a.vector", complex_, atoms)
    except (ValueError, struct.error, IndexError) as e: return job, f"case.vector: {e}"
    if head1 != head2: return job, "case.vector: headers differ"
    if len(k1) != len(k2): return job, "case.vector: number of k-points"
    worst = 0.0; states = 0; groups = 0
    for kp, ((a1, b1, s1), (a2, b2, s2)) in enumerate(zip(k1, k2)):
        if a1 != a2 or b1 != b2: return job, f"case.vector: k-point {kp + 1}: header or plane waves differ"
        states += len(s1)
        i = 0
        while i < len(s1):
            j = i + 1
            while j < len(s1) and s1[j][0] - s1[j - 1][0] < GROUP: j += 1
            if j == len(s1) and i > 0 and len(s1) > 1: break     # may continue above the window
            w1 = [sum(c) for c in zip(*(s[1] for s in s1[i:j]))]; w2 = [sum(c) for c in zip(*(s[1] for s in s2[i:j]))]
            worst = max(worst, max(abs(p - q) for p, q in zip(w1, w2)) / max(1.0, max(w1))); groups += 1
            i = j
    if worst > VECTORS: return job, f"case.vector: weights of the eigenvectors differ by {worst:.1e}"
    r3 = subprocess.run([hs.dump, "a", "ours.ham"] + ["complex"] * complex_, cwd=d, env=ds.env, capture_output=True, text=True)
    if r3.returncode: return job, f"dump_hs: {r3.stderr.strip()[-200:]}"
    matrices = first_matrices(f"{d}/ours.ham", complex_)
    res1, res2 = (residual(matrices, first1), residual(matrices, first2)) if first1 else (0.0, 0.0)
    if res1 > RESIDUAL: return job, f"case.vector of the original: residual {res1:.1e}"
    if res2 > RESIDUAL: return job, f"case.vector: residual {res2:.1e} (original {res1:.1e})"
    shutil.rmtree(f"{work}/{job}")
    return job, None, (states, energy, worst, complex_, groups, res1, res2)

def main():
    hs.build()
    if not os.path.isdir(f"{work}/structs"):
        subprocess.run([sys.executable, f"{here}/make_structs.py", f"{work}/structs"], check=True, capture_output=True)
    synthetic = sorted(f[:-7] for f in os.listdir(f"{work}/structs"))
    low = [s for s in synthetic if s.startswith("l")]
    groups = [s for s in synthetic if s.startswith("g")]
    crystals = list(ds.CRYSTALS)
    jobs = ["si", "si+c", "gaas", *crystals, *[c + "+lo" for c in crystals], *[c + "+helo" for c in crystals], *[c + "+lo+c" for c in crystals[1::2]], *[c + "+lo+rk5.5" for c in crystals[::3]],
            *[c + "+hdlo+lo" for c in crystals[1::3]], *[c + "+hdlo" for c in crystals], *[c + "+hdlo+c" for c in crystals[::2]], *low[::3], *[s + "+lo" for s in low[1::4]], *groups[::8], *[g + "+lo" for g in groups[3::12]]]
    jobs = [j for j in jobs if only in j]
    failures, good, refused = [], [], []
    with ThreadPoolExecutor(8) as pool:
        for result in pool.map(case, enumerate(jobs)):
            if result[1]: failures.append(result[:2])
            elif isinstance(result[2], str): refused.append((result[0], result[2]))
            else: good.append(result[2])
    print(f"lapw1: {len(good)} of {len(jobs) - len(refused)} cases agree with the original, {sum(1 for g in good if g[3])} of them complex")
    print(f"  {sum(g[0] for g in good)} eigenvalues within {max((g[1] for g in good), default=0):.1e} Ry; "
          f"{sum(g[4] for g in good)} groups of eigenvectors, weights within {max((g[2] for g in good), default=0):.1e}; case.nsh identical")
    print(f"  residuals of the vectors of the first k-point: at most {max((g[6] for g in good), default=0):.1e} of the largest element of H "
          f"(original: {max((g[5] for g in good), default=0):.1e})")
    reasons = {}
    for job, why in refused: reasons.setdefault(why.split(":")[0] if why.startswith("overlap singular") else why, []).append(job)
    for why, names in reasons.items(): print(f"  not compared, {why}: {len(names)} ({' '.join(names[:4])}{' ...' if len(names) > 4 else ''})")
    for job, why in refused:
        if why.startswith("overlap singular"): print(f"  {job}: {why}")
    for job, problem in failures: print(f"  FAILED {job}: {problem[:300]}")
    sys.exit(bool(failures))

if __name__ == "__main__": main()
