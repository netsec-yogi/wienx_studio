# Scientific validation

What was actually run, and what it showed. Levels follow MASTER_PROMPT.md, part 12.1.

## Level 1 and 2: mathematical and numerical checks (run by `cargo test` and from the application)

| Check | Quantity | Tolerance | Measured (2026-12-24, this machine) |
|---|---|---|---|
| Hermitian eigenproblem, random 60×60 | max \|AV − VΛ\| / max \|A\| | 1e-13 | 9.8e-15 |
| Eigenvectors unitary | max \|VᴴV − 1\| | 1e-13 | 5.8e-15 |
| Eigenvalue sum equals trace | \|Σλ − tr A\| | 1e-12 | 1.5e-13 |
| Second-difference matrix, closed-form eigenvalues | max \|λ − exact\| | 1e-13 | 1.3e-14 |
| Generalized problem H C = S C Λ | max \|HC − SCΛ\| / max \|H\| | 1e-12 | 9.9e-15 |
| S-orthonormal vectors | max \|CᴴSC − 1\| | 1e-12 | 4.4e-15 |
| Cholesky reconstruction | max \|LLᴴ − S\| / max \|S\| | 1e-14 | 4.3e-16 |
| Indefinite matrix refused by Cholesky | refused or not | – | refused |
| Linear system, 3 right-hand sides | scaled residual | 1e-14 | 6.2e-15 |
| Singular matrix refused | refused or not | – | refused |
| Dirac energies of hydrogen-like ions, Z = 1, 14, 47, 92, 8 shells | max \|E/E_exact − 1\| | 1e-8 | 8.4e-9 |
| Spherical harmonics, Unsöld sum rule, l ≤ 10 | max deviation | 1e-13 | 4.7e-15 |

A deliberately wrong backend (eigenvalues off by 1e-9, no Cholesky) fails four of these checks in the test
`a_wrong_backend_is_caught`, so the checks can fail.

## Level 3: independent benchmarks

| Subject | Check | Result |
|---|---|---|
| Symmetry search | Number of operations for diamond (192 in the conventional cell, point group order 48), zinc blende (96, 24, no inversion), hcp (24), primitive fcc rhombohedron (48), tetragonally distorted perovskite (8), triclinic cells (2 and 1); closure under multiplication | all as known from the International Tables |
| CIF import | α-quartz, 2 sites and 6 operations → 9 atoms; Si–O distance and density | 1.61 Å and 2.65 g/cm³, as known |
| Structure summary | Density of rock salt from the cell | 2.163 g/cm³ |
| Free-atom solver | PBE total energies of He, Ne, Ar | within 2 mHa of values recalled from the literature (not looked up) |

## Level 4: comparison with WIEN2k 24.1

Bit-for-bit comparison of output files; details and the list of inputs in
[docs/RUST_MIGRATION_ROADMAP.md](docs/RUST_MIGRATION_ROADMAP.md).

| Program | Runs | Result |
|---|---|---|
| `nn` | 95 bundled structures | 87 identical, 1 regrouped as intended, 5 refused, 2 timeouts of the original |
| `symmetry` | 94 | 83 identical, the rest explained case by case |
| `kgen` | 622 | 609 identical, 13 where the original fails or there is no symmetry |
| `lstart` | 519 | all identical |
| `lcore` | 517 | all identical (core stress tensor not implemented) |
| `dstart` | 110 cases (312 runs) | all density files (`clmsum`, `clmup`, `clmdn`, `clmsc`) and `in0_std` identical; reference rebuilt with `tau_mode` initialised and without vectorised math, see below |
| Coulomb potential (`lapw0`, first stage) | 114 cases | 28.3 million numbers (moments, plane-wave coefficients, surface values, potential at every radial point) identical including the sign of zeros; `case.vcoul` byte-identical. Reference on one thread, `charge.f` without OpenMP, see below |
| Exchange-correlation in the spheres (`lapw0`, `xcpot1`) | 90 cases | 8.6 million numbers (potential and energy density of every harmonic at every radial point, number of directions, fit deviation) identical including the sign of zeros. LDA, PBE, PBEsol; no spin polarization. Reference on one thread, `omp simd` sums of `xcpot1.f` and `srolyl.f` compiled as written |

`dstart`: the stock gfortran build of the original is not a usable reference (an uninitialised variable sends it
down the wrong branch, and vectorised `exp`/`sin` change the last digits). `validation/compare_dstart.py` therefore
rebuilds it with `tau_mode=.false.` and `-fno-tree-vectorize`; both changes are described in
[docs/NUMERICAL_ALGORITHMS.md](docs/NUMERICAL_ALGORITHMS.md). A regression test (`wienx-density/tests/silicon.rs`)
compares the silicon density with a stored file from that reference.

## Levels 5 and 6

Not applicable yet: nothing runs in parallel, and only one environment has been used.

Exchange-correlation in the spheres: `validation/compare_xc.py` uses the same instrumented copy, which prints at
the end of `xcpot1` the fitted potential and energy density (17 digits). Cases: the reference SCF cases, real
crystals of every lattice type, synthetic low-symmetry and space-group structures; variants with LDA and PBEsol,
long LM lists and angular rules of order 7 to 30 (266 to 1730 directions). Independent of the original: unit
tests compare the analytic angular derivatives with finite differences, the gradient quantities with those of a
polynomial, the Lebedev grids with exact integrals of monomials, and a spherical density must give √4π times the
functional in the constant harmonic and nothing in the others. Regression test: `tests/silicon.rs` against the
stored dump `validation/golden/lapw0_si.xc`.

Coulomb potential: `validation/compare_coulomb.py` adds write statements to a copy of the original `lapw0` that
print the intermediate and final numbers with 17 digits, and compares them one by one; the cases vary the
lattice type, site symmetry, `NCON` (3 to 19), the cell charge and the length of the LM lists. The original's
result depends in the last digits on the number of threads and, through an `omp simd` directive in its radial
integration, on the vector width of the compiler; the reference is therefore run on one thread with that routine
compiled without OpenMP (DECISIONS D-017). Regression tests: `wienx-potential/tests/silicon.rs` (stored `vcoul`
of the original) and `tests/madelung.rs`, which needs no reference: two point nuclei in a uniform electron
background on the CsCl sites must differ in their potential constants by `2 (Z₁-Z₂) α/d`, α = 1.762674773.
It agrees to 1e-8 Ry.

## Defects found in the reference

Listed in [docs/NUMERICAL_ALGORITHMS.md](docs/NUMERICAL_ALGORITHMS.md).
