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

`dstart`: the stock gfortran build of the original is not a usable reference (an uninitialised variable sends it
down the wrong branch, and vectorised `exp`/`sin` change the last digits). `validation/compare_dstart.py` therefore
rebuilds it with `tau_mode=.false.` and `-fno-tree-vectorize`; both changes are described in
[docs/NUMERICAL_ALGORITHMS.md](docs/NUMERICAL_ALGORITHMS.md). A regression test (`wienx-density/tests/silicon.rs`)
compares the silicon density with a stored file from that reference.

## Levels 5 and 6

Not applicable yet: nothing runs in parallel, and only one environment has been used.

## Defects found in the reference

Listed in [docs/NUMERICAL_ALGORITHMS.md](docs/NUMERICAL_ALGORITHMS.md).
