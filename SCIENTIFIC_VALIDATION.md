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
| Exchange-correlation between the spheres (`lapw0`, `xcpot3`) | 62 dense cases, 4 with vacuum | Star coefficients of potential and energy density within 1e-11 of the largest coefficient; largest difference 8.4e-13 (dense), 3.9e-13 (vacuum). Tolerance, not identity: Fourier transforms (D-019) |
| Files of `wienx lapw0` (`vcoul`, `r2v`, `vtotal`, `vsp`, `vns`, `scf0`) | 72 dense cases (4 on self-consistent densities), 4 with vacuum | `vcoul` and `vsp` byte-identical; in `r2v`, `vtotal`, `vns` the spheres identical as printed (13 digits), plane-wave lists within 1e-11 of the largest coefficient (largest difference 9.7e-13); `scf0` identical except a unit of the last digit in numbers summed from plane waves. The `scf0` files held 107 electric field gradients, 104 force lines and 38 low-density averages |
| Energy integrals (`lapw0`, `energy`, `rean3`) | 89 dense cases, 4 with vacuum | `:DEN` and the interstitial integral in all cases, `:INTRV` and `:EXC` in the 32 runs with `KXC`, the background correction in 6 charged cells: within 1e-11 relative (largest difference 8.7e-14; vacuum 2.7e-14) |
| `wienx lapw0` inside the SCF cycle of the original (`scf_with_lapw0.sh`) | Si, GaAs | Same initialisation, original `lapw1`, `lapw2`, `lcore`, `mixer`, one thread. Si: `:ENE`, `:FER`, `:DEN` of all 11 iterations identical as printed. GaAs, 12 iterations: `:ENE` within 2e-8 Ry, `:FER` within 1e-10 Ry, `:DEN` within 1e-8 Ry |
| Atomic part of `lapw1` (`atpar`, `select`, `outwinb`, `abc`, `cbcomb`), `compare_atpar.py` | 159 cases (plus 4 refused by both, 11 stopped by the original for overlapping spheres) | 5.2 million numbers identical (zeros regardless of sign), and the lines of `case.output1` and `case.scf1` | **Identical** |
| Lattice, sphere check and plane-wave lists of `lapw1` (`latgen`, `rotdef`, `nn`, `coors`, `lopw`), `compare_coors.py` | 179 cases, 6 k-points each (plus 19 with overlapping spheres and 3 without enough plane waves for the local orbitals, refused by both) | 94 million numbers and labels identical: lattice, rotations, every plane wave with its length, the cut at `NMATMAX`, the plane waves of the local orbitals | **Identical** |
| Overlap and Hamiltonian of `lapw1` (`hamilt`, `hns`, `rdswar`, `warpin`), `compare_hs.py` | 186 cases, 102 of them complex, with and without the non-spherical terms (plus 24 refused by both). In 90 cases the overlap is not positive definite and the original stops; the matrices it has written are compared | Overlap: 187 million elements identical bit for bit. Hamiltonian without the non-spherical sphere terms: identical. Full Hamiltonian: every element within 1.1e-14 of the largest (tolerance 1e-13, D-021). Reference: the original built without the `omp simd` directives of `hamilt.F`; the untouched build agrees within 1.6e-14 in 183 cases and within 5.8e-10 in three with second-derivative local orbitals and a nearly singular overlap | **Identical / within tolerance** |
| Complete `wienx lapw1` (`seclr4`, `prtkpt`, `tapewf`, `prtres`, `forfhs`), `compare_lapw1.py` | 105 cases, 61 of them complex, 6 k-points each. Not comparable: 67 variants whose overlap is not positive definite (both programs stop), 19 with overlapping spheres, 8 without enough plane waves, 1 whose overlap is singular to rounding (the original returns a state with coefficients of 1e8 that the new solver does not) | 144,218 eigenvalues within 1.1e-11 Ry (tolerance 1e-10); `case.energy` and `case.scf1` otherwise equal as printed; `case.nsh` byte-identical; headers, k-points and plane-wave indices of `case.vector` identical; for every group of degenerate eigenvalues the summed squared coefficients agree within 3.7e-8 of the largest; vectors of both programs solve the eigenproblem of the compared matrices (residual at most 1.9e-14 of the largest element of H). Run with the solver on `faer` kernels; the plain reference solver gave the same picture (8.8e-12 Ry, 2.2e-14) | **Within tolerance** (the original leaves this step to LAPACK, D-022) |
| Fermi energy and weights of `lapw2` (`fermi`, `fermi_tetra`, `dos`, `efermi`, `totnos`, `efi`, `samfac`, `weight`, `eweigh`, the lines of the main program up to `:GMA`), `compare_fermi.py` | 83 cases (19 more could not be prepared: `lapw1` refuses them at the small basis used here), ten variants of `case.in2` each: number of electrons as it is, lowered and raised by whole and fractional numbers; `TETRA` with 0, 101, -0.003, 0.004, -100.5; three settings of the separation parameters; meshes of 30 to 500 points in the zone, some shifted, up to 198 irreducible k-points. The original runs in its mode `FERMI` | `case.weight` (Fermi energy, separation energy, energy and weight of 3,563,660 states, 17 digits each) and `case.scf2` (20,555 lines: gap, band ranges and occupation, `:NOE`, `:FER`, `:GMA`) byte-identical | **Identical** |
| `wienx lapw1` inside the SCF cycle of the original (`scf_with_wienx.sh`) | Si, GaAs | Same initialisation, original `lapw0`, `lapw2`, `lcore`, `mixer`, one thread. Si: `:ENE`, `:FER`, `:DEN`, `:SUM`, `:GAP` of all 10 iterations equal as printed. GaAs (complex version): 12 iterations in both runs, total energy within 2e-8 Ry in every iteration, final Fermi energy equal as printed. With `wienx lapw0` and `wienx lapw1` together, GaAs: 14 iterations in both runs, final total and Fermi energy equal as printed, largest difference of the total energy on the way 1e-8 Ry | **Agrees** |
| Valence density of `lapw2` (`latgen`, `rotdef`, `atpar`, `abc`, `harmon`, `l2main`, `lomain`, `csplit`, `psplit`, `p3splt`, `d5splt`, `f7splt`, `charge`, `fourir`, `getfft`, `stern`, `outp`), `compare_alm.py` | 100 cases (66 complex; 23 more could not be prepared: `lapw1` refuses them at the small basis used here); variants of `case.in1` with local orbitals, APW+lo, `HDLO`; meshes of 30 to 500 points. The original has write statements added, is built without vectorization and with `charge.f` without OpenMP, and runs on one thread | Setup (lattice, rotations, radial functions, 273,110 numbers): identical at 17 digits. Matching coefficients of the first three k-points (17,415,376 numbers): within 1.2e-16 of the largest of the case. Sphere density of every harmonic, partial charges, sums over the cell (4,998,186 numbers): within 1.1e-15 of the largest of their block. `case.clmval`: sphere part 1,279,676 lines, numbers within 1e-11 of the largest of their function or one unit of the last digit; interstitial part 12,854,574 stars in the same order, coefficients within 4.9e-14 of the largest. `case.scf2` and `case.weight` as written by `wienx lapw2`: byte-identical in all 100 cases | **Identical** (`scf2`, `weight`, setup), **within tolerance** (D-023) otherwise |
| `wienx lapw2` inside the SCF cycle of the original (`scf_with_wienx.sh`) | Si, GaAs | Same initialisation, original `lcore`, `mixer`, one thread. `lapw2` alone, Si: 10 iterations in both runs; `:FER`, `:DEN`, `:SUM`, `:GAP` of all iterations equal as printed, `:ENE` within 1e-8 Ry on the way and equal at the end. `lapw0`, `lapw1`, `lapw2` together: Si the same result; GaAs (complex) 12 iterations in both runs, final total energy within 2e-8 Ry, final Fermi energy and gap equal as printed | **Agrees** |
| `wienx mixer`, straight mixing (`compare_mixer.py`) | 100 cases (66 complex), three runs each | Original linked with WIEN2k's own BLAS (D-025), `charge.f` without OpenMP. Runs: old density and PRATT factor 0.05/0.2/0.5/1; no old density; second step without renormalization. `case.scfm`, `case.clmsum`, `case.struct` byte for byte (42.4 million lines) | **Identical** |
| `wienx mixer`, first step of MSR1 (`compare_mixer.py`, fourth run) | 100 cases (66 complex, 16 with pseudo-charge compensation) | Same reference. From the density of `dstart`, template `case.inm`. `case.scfm`, `case.clmsum`, `case.struct` and the state files `case.broyd1`, `broyd2`, `broyd2001` byte for byte | **Identical** |
| `wienx mixer`, MSR1 with history (`record_mixer.sh`, `compare_msr1.py`) | 62 calls recorded from cycles of the original: Si 10, GaAs 12 and 14, MoS2 13, Te 12, restart from converged Si 1 | Every call repeated from the state files of the original. Calls 1 and 2 of each cycle: all files byte for byte. Later calls (D-026): `case.scfm` equal except sign of `:SING` projections, `:DTRUS` counts, last digits, order of eigenvalues; mixed density within 1.1e-10 of the largest number of its block; state files within 4e-11 | **Agrees** (0 refused, 0 problems) |
| `wienx mixer`, MSR1 under stress (`compare_msr1.py --stress`) | Si, GaAs, MoS2, Te: 156 chained calls | Late state of a recorded cycle with the new density replaced by blends with that of iteration 1 (rising residuals: rejected step `BACK`, step back, straight step `PRATT`), and new histories from a nearly converged density (restart mode with the files `.BLim`, `.Restart`). Rejected steps and the two first calls of a restart byte for byte; others as above | **Agrees** in 155 calls; 1 call of MoS2 differs by 3e-8 in the density (4 printed plane waves in the 9th digit): the original changes by the same amount there when the 13th digit of its input is changed (D-026) |
| `wienx scf` alone with MSR1 (`SCHEME=MSR1 scf_alone.sh`) | Si, GaAs | Unmodified WIEN2k from the same initialisation, one thread. Si: 10 iterations both, `:FER`, `:DEN`, `:SUM`, `:GAP`, `:DIS`, `:MIX` equal as printed in every iteration, `:ENE` within 1e-8 Ry. GaAs: 14 iterations both, `:ENE` within 1e-8 Ry in every iteration, `:FER` within 1.1e-8 Ry, `:DEN`/`:SUM` within 4e-6/1e-6 Ry mid-cycle and 1e-8/3e-9 at the end | **Agrees** |
| `wienx scf` stopped and started again (`RESTART=3 SCHEME=MSR1 scf_alone.sh`) | Si, GaAs | Unmodified WIEN2k from the same initialisation, one thread; both sides run 3 iterations (`-i 3`), then are started again without `-NI` (the history of the mixer is removed) and run to convergence. Si: 13 iterations in both, `:ENE`, `:DIS`, `:MIX`, `:FER`, `:DEN`, `:SUM`, `:GAP` equal as printed in every iteration. GaAs: 15 in both, `:ENE` within 1e-8 Ry, `:FER` within 9e-10 Ry, `:DEN` within 1.4e-7, `:SUM` within 3.8e-8 Ry, `:DIS`, `:MIX`, `:GAP` equal as printed; last values equal |
| `wienx calculate -continue` after a kill (`validate_continue.py`). **No original exists for a killed process**; the reference is the uninterrupted calculation by WienX | Si, GaAs (`-sgroup`, `-prec 1`, `-ec 0.00001 -cc 0.0001`) | The engine is killed with SIGKILL at the steps `nn`, `lstart`, `dstart` of the initialisation, in `lapw0` and `lapw1` of iteration 1, `lapw2` of 2, `lcore` and `mixer` of 3, and twice in one calculation (`lapw1` of 2, `mixer` of 4), then continued. All 18 continued calculations converge. After a kill in the initialisation everything is repeated and `case.scf` equals that of the uninterrupted run but for the two label lines (same iterations: Si 9, GaAs 10). After kills in the cycle the initialisation is kept, the iterations are numbered on (Si 9 to 11 in all, GaAs 10 to 13) and the energy is within 4.7e-7 Ry (Si) and 8e-8 Ry (GaAs) of the uninterrupted one, the limit of the convergence test being 1e-5 Ry |
| All five programs inside `run_lapw` of the original (`scf_with_wienx.sh ... lapw0,lapw1,lapw2,lcore,mixer`) | Si, GaAs | Same initialisation, PRATT 0.2 in both runs, one thread: 44 iterations in both runs for each; `:ENE`, `:DEN`, `:GAP` equal as printed in every iteration, `:FER` within 1e-10 Ry, `:SUM` within 1e-9 Ry | **Agrees** |
| `wienx init` (`compare_init.py`) | 162 structures (examples of WIEN2k, test materials, synthetic), nine sets of options in turn | `init_lapw -b` with the same options, `dstart` with `tau_mode` defined. All files that later steps read (struct files, `inst`, the inputs, `klist`, `kgen`, `clmsum`, `.lcore`): **identical in 139** (35,545,148 lines; 3 with a different sign of zero translations); 19 stopped by both; 4 differ by recorded defects of the original `symmetry`; none different otherwise |
| `wienx setrmt` (`compare_setrmt.py`) | the 162 structures of the init comparison, four calls each (no option, `-r 3`, `-orig`, `-a`) | `setrmt_lapw`: `case.struct_setrmt` byte for byte, the printed table, the `nn` output inside: **identical in 647 of 647 calls** |
| `wienx setrmt`, then `wienx init` (`SETRMT=1 compare_init.py`) | the same 162 structures | `setrmt_lapw`, copy, `init_lapw -b`: all files **identical in 139**; 19 stopped by both; 4 with recorded defects of the original `symmetry`; 0 different |
| `wienx struct expand -elements`, `wienx sgroup`, `wienx setrmt`, `wienx init` (`SGROUP=1 compare_init.py`): the way of a calculation from the structure of a project | the same 162 structures, each written anew atom by atom (lattice `P` or `H`, atoms named by their element, radii 2.0) | `sgroup` (built without optimisation), copy, `setrmt_lapw`, copy, `init_lapw -b`: all files **identical in 146** (20,117,056 lines); 15 stopped by both (`nn`: spheres too small); 1 with a recorded defect of the original `symmetry` (group 622); 0 different. The first run had one difference (CoO: `sgroup` writes the cubic cell with angles 90.000003, the original `symmetry` writes 90.000000): an omission of the migrated `symmetry`, corrected (docs/NUMERICAL_ALGORITHMS.md) |
| `wienx sgroup -tol T -exact` (`validate_exact.py`): rounded positions made exact. **No original exists for this step**; the reference is the exact structure each test starts from | 1484 structures (as for `sgroup`, one setting per space group; as given and written atom by atom), each with positions rounded to 4 decimals (T = 0.0002), to 3 decimals with the cell edges (T = 0.002), and moved at random by up to 3e-5 (T = 0.0002): 4452 cases | Required: lattice type, number of sets and space group of the exact structure; no coordinate changed by more than 2 T; the original `sgroup` at 0.00001 finds the result unchanged (lattice type, cell volume, group, sizes of the sets; it may choose another of the equivalent origins or axes) and writes the same file as `wienx sgroup`; `setrmt` and `init` accept it where they accept the exact structure; neighbour distances of every set as in the exact structure within 6 × damage × longest edge. **4222 recovered** (1437, 1397 and 1388 of 1484 for the three kinds of damage; 2827 with all checks, for 1395 `nn` refuses the exact structure too, so the last two do not apply), **77 as a subgroup** (the other checks pass), **153 refused** (lattice and operations found with T contradict each other, the operations are no group, or the result is not found the same when analysed again), **0 wrong** |
| `wienx sgroup` (`compare_sgroup.py`; reference built by `build_sgroup_reference.sh`) | 5435 struct files: the examples of WIEN2k, si, gaas, the crystals and all synthetic structures, each as it is, written atom by atom (`+expanded`), with one sort per element (`+merged`), with positions moved by up to 3e-5 or 3e-6 (`+noise`), every output given once more (`+again`: all centred lattice types as input), unusable files; and three structures for each of the 230 space-group settings (general positions, lattice `P`; as tabulated, origin shifted, axes permuted) | `sgroup` as `x sgroup` calls it: report and struct file byte for byte in **5103 cases** (1,478,336 lines); **331 refused by both with the same message**; 1 refused by WienX alone by rule (operations that are no group, where the original writes P1 with two operations: D-032, defect D-28); **0 different otherwise**. With tolerances 0.0001, 0.001 and 0.01 on both sides (`TOL=…`): 5089, 5089 and 4690 identical, 343, 332 and 557 refused by both, 0 different. All 230 space groups occur, and each generated structure is found as the group it was made from (1380 of 1380). The comparison notices a reference run with another tolerance (17 of 134 cases flagged) |
| decision tables of `wienx-sgroup` (test `decisions_are_those_of_the_original`) | every lattice with every combination of three operations (orthorhombic family) and of one (monoclinic), 11.2 million questions; the whole choice of axes for 37 point groups × 15 lattices and 6000 random sets of operations | answers of `chk_orthorombic`, `chk_monoclinic`, `new_transl` of the original, recorded by `tools/sgroup_tables/harness.c` in `validation/golden/sgroup/decisions.txt`: identical |
| `wienx init` and `wienx scf` from the struct file (by hand) | GaAs, all defaults | `init_lapw -b` and `run_lapw -ec 0.000001 -cc 0.00001`: 12 iterations and −8410.43950962 Ry in both; four printed lines of the cycle differ in the last digit |
| `wienx testconv` (`compare_testconv.py`) | six recorded cycles of Si and GaAs, cut after every iteration | `testconv` of WIEN2k, limits 0 to 0.1 for `:ENE` and 0 to 1 for `:DIS`: flag, limit, difference and last value as printed, 1,584 tests | **Identical** |
| `wienx scf`: the cycle by WienX alone (`scf_alone.sh`) | Si, GaAs | Unmodified WIEN2k (`run_lapw`, PRATT 0.2, `-ec 0.000001 -cc 0.00001`) from the same initialisation. Si: 44 iterations in both; GaAs: 45 in both. `:ENE`, `:FER`, `:DEN`, `:GAP` equal as printed in every iteration, `:SUM` within 1e-9 Ry; first line of `case.in1` (20 digits, carried through all iterations) identical; 24 of 6,803 (Si) and 63 of 9,674 (GaAs) lines of `case.scf` differ, in last digits and in notes on rescaling by 1.00000000. Against the run in which `run_lapw` drives the WienX programs (Si): `case.scf` identical line for line | **Agrees** |

`dstart`: the stock gfortran build of the original is not a usable reference (an uninitialised variable sends it
down the wrong branch, and vectorised `exp`/`sin` change the last digits). `validation/compare_dstart.py` therefore
rebuilds it with `tau_mode=.false.` and `-fno-tree-vectorize`; both changes are described in
[docs/NUMERICAL_ALGORITHMS.md](docs/NUMERICAL_ALGORITHMS.md). A regression test (`wienx-density/tests/silicon.rs`)
compares the silicon density with a stored file from that reference.

## Levels 5 and 6

Not applicable yet: nothing runs in parallel, and only one environment has been used.

Exchange-correlation between the spheres, potential files and energy: `validation/compare_mesh.py`,
`compare_potential.py` and `compare_energy.py`. The first and the last read 17-digit dumps of the instrumented
copy (after `xcpot3` and after `ENERGY`), the second compares the files the original writes with the option
`R2V`. Cases: the reference SCF cases, real crystals of every lattice type, synthetic low-symmetry and
space-group structures, an atom in a box and a layer with vacuum (which exercise the low-density average);
variants with LDA and PBEsol, meshes chosen by the program and other enhancement factors, the `KXC` components,
cells charged with 0.3 electrons, and the self-consistent densities of the two reference SCF runs. Why a tolerance: the original transforms with FFTW and inverts the matrix of
its gradient fit with LAPACK, so its last digits cannot be reproduced by other transforms (D-019); the
tolerance is 1e-11 relative, the measured differences are a factor of ten or more below it. Independent of the
original: unit tests check that the gradient fit recovers a quadratic exactly for the 27-point and the
hexagonal 21-point stencil, that a uniform density gives the functional in the constant term only, that the
step function is zero in a sphere and one outside and that its product with a constant returns its own
coefficients, the energy routine against integrals written out by hand, and the eigenvalue routine of the field gradient
against `A v = λ v` for symmetric matrices. Regression test: `tests/silicon.rs`
against `validation/golden/lapw0_si.mesh`, `.vsp`, `.vns`, `.scf0` and the energies printed by the original.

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
