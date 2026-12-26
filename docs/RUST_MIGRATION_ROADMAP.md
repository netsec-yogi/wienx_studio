# Rust migration roadmap

## Status

| Item | State |
|---|---|
| Phase 1: inventory, architecture, dependencies, workflow | Done |
| Phase 1: algorithms of the SCF core | First reading done; details remain per module |
| Phase 1: reference build | Done: serial, gfortran 13.3, OpenBLAS, FFTW 3, no Libxc or MPI |
| Phase 1: reference SCF runs | Si and GaAs done; the rest of the regression set is open |
| Permission from the authors | Given by Prof. Blaha, as stated by the project owner on 2026-12-24 |
| Phase 2 | Started: workspace and comparison tools exist; linear algebra and CI are open |
| Phase 3 | Started, see the migration record |
| Phase 4 | `struct` I/O, `nn`, `symmetry`, `kgen`, `lstart` done; `lcore` done except the core stress tensor; `dstart` done for the standard mode; `lapw0` done without spin polarization |

## Permission

The WIEN2k licence requires **written** permission to incorporate its code into another program (see [EXTERNAL_DEPENDENCIES.md](EXTERNAL_DEPENDENCIES.md)). Keep the document with the project and check that it covers:

- translating the code to Rust,
- who may receive the result, and under what licence,
- use of the WIEN2k name in the software and crate names,
- the GPL files in the mixer, whose copyright holder is L. D. Marks.

If permission is refused, the alternative is an independent LAPW code written from published papers, by people who have not worked from this source. It could read WIEN2k files but would not be a migration.

## Phases

A phase starts only when the previous one meets its criteria.

| Phase | Scope | Exit criteria |
|---|---|---|
| 1. Assessment | These documents, reference build | Reference SCF results stored for the regression set |
| 2. Foundation | `core`, `linear-algebra`; tool that runs an original program and compares files | CI passes; eigensolver accuracy met; `faer` benchmarked against OpenBLAS or MKL |
| 3. Mathematics | Harmonics, Gaunt, 3j, Bessel, mesh, integration, radial solvers, FFT | Analytic cases pass; output matches the original routines |
| 4. Crystal and atoms | `struct` I/O, `nn`, `symmetry`, `kgen`, `lstart`, `lcore`, `dstart` | Match on all 24 bundled structures |
| 5. LAPW | `lapw1`, `lapw2`, `lapw0` (LDA, PBE), then `lapwso` | Each works in place of the original inside an original SCF run |
| 6. SCF | `mixer`, run control, forces, restart, `lapwdm`, `orb` | Converged results match with no original program involved |
| 7. Performance | Threads, then MPI, then GPU | Measured against the original on the same hardware |
| 8. Compatibility | Remaining formats, script-equivalent commands | Mixed original and Rust workflows pass |
| 9. Validation | Full regression set, more functionals, properties, `hf`, `nlvdw`, `nmr` | Report with every deviation explained |
| 10. Release | Packaging, user documentation | Clean install completes a tutorial run |

## Module order

`struct` I/O -> `nn` -> `symmetry` -> `kgen` -> `lstart` -> `lcore` -> `lapw1` -> `lapw2` -> `lapw0` -> `dstart` -> `mixer` -> run control

Because programs communicate through files, one Rust program can replace one original program at a time. Any discrepancy is then confined to a single step.

`sgroup` was first left aside as not on the critical path. It became necessary for calculations that start from a structure without known symmetry and is migrated (`wienx-sgroup`, DECISIONS D-030).

## Size

| Part | Code lines |
|---|---:|
| SCF core, Fortran | about 112,000 |
| Other Fortran, excluding BLAS/LAPACK | about 187,000 |
| Scripts | about 52,000 |

The amount of distinct logic is smaller, because of duplicated helpers, embedded libraries and data tables. Commit to the SCF core first and treat each property program as a separate deliverable.

## Starting tolerances

Revise these after measuring how much the original varies between compilers, BLAS libraries and thread counts.

| Quantity | Tolerance |
|---|---|
| Symmetry operations, k-points, integers | Exact |
| Special functions | 1e-12 relative |
| Atomic and core eigenvalues | 1e-6 Ry |
| Band eigenvalues, same potential | 1e-6 Ry |
| Eigenvectors | Compare subspaces; overlap within 1e-8 of 1 |
| Converged total energy | 1e-5 Ry per atom |
| Converged density | 1e-5 electrons per atom, integrated difference |
| Forces | 0.1 mRy/bohr |

Bitwise agreement is not a goal. The original itself is sensitive to compiler options and thread count.

## Regression set

| Case | Covers |
|---|---|
| Si | Inversion symmetry, real matrices |
| GaAs | No inversion, complex matrices, semicore states |
| Al, Cu | Metals |
| Fe, Ni | Spin polarization |
| TiO2 | Forces and relaxation |
| Au or Pb | Spin-orbit coupling |
| NiO | Antiferromagnetism, DFT+U |
| Graphite | Anisotropic cell, van der Waals |
| Al2O3, YBa2Cu3O7 | Bundled structures with larger cells |

## Main risks

| Risk | Response |
|---|---|
| Permission refused or limited | Settle before Phase 2 |
| Diverged copies of shared routines | Compare every copy before merging |
| Convention errors (phases, normalization) | Fix by test in Phase 3 |
| Mixer heuristics | Judge by converged result, not path |
| Suspected defects in the original | Ask the authors; support a legacy-compatible mode |
| Eigensolver slower than MKL or ELPA | Selectable backends |
| Uneven precision in the original | Keep a legacy constants set for comparison |

## Reference results

Original programs, PBE, RKmax 7, 1000 k-points, converged to 1e-6 Ry and 1e-5 e. Files are in `validation/reference/`.

| Case | Total energy (Ry) | Fermi energy (Ry) |
|---|---:|---:|
| Si, a = 10.2625 bohr | -1160.14339288 | 0.3908401158 |
| GaAs, bundled structure | -8410.46549263 | 0.3393600258 |

Si gave identical printed values with 1 and 4 threads.

## Migration record

| Original routine | Rust | Validation against the original | State |
|---|---|---|---|
| `ylm.f` | `wienx-math::harmonics` | l up to 10, 6 directions, within 5e-15 | Migrated |
| `gaunt.f`, `t3j.f`, `t3j0.f` | `wienx-math::coupling` | 5,905 coefficients, within 1e-14 | Migrated |
| `sphbes.f`, `dvbes1.f` | `wienx-math::bessel` | Within 6e-14 for x > 0.1; 2e-10 below, where the original truncates its series | Migrated, deliberately more accurate |
| `charge.f` | `wienx-math::mesh` | 1 to 781 points, within 1e-14. Simpson option not included | Migrated |
| `outwinb.f` | `wienx-atomic::scalar_relativistic` | 24 cases, Z = 1, 14, 79, within 2e-12. `LDMTest` options not included | Migrated |
| `readstruct.f`, `strwri.f` | `wienx-crystal` | Original `nn` and `symmetry` give the same results for all 24 bundled structures after a Rust rewrite | Migrated |
| `SRC_nn` | `wienx-geometry`, `wien2k nn` | 589 structures: `outputnn` and `nnshells` identical apart from the title lines and trailing blanks; `struct_nn` has the same content (45 cases) | Migrated |
| `SRC_symmetry` | `wienx-symmetry`, `wien2k symmetry` | 577 of 588 structures agree. The other 11 are explained below | Migrated, defects of the original not copied |
| `SRC_kgen` | `wienx-electronic-structure::kmesh`, `wien2k kgen` | 4,095 meshes: `klist`, `kgen` and `outputkgenhf` identical | Migrated |
| `SRC_lstart` | `wienx-atomic::{configuration, dirac, free_atom, free_atom_files}`, `wien2k lstart` | 519 runs, Z = 1 to 103: all files identical, kinetic energy densities after correcting one index in the original | Migrated |
| `SRC_lstart` functionals LDA, PBE, PBEsol, WC | `wienx-density-functional` | Through the `lstart` runs; potentials also checked as numerical derivatives of the energy | Migrated |
| `SRC_lcore` | `wienx-atomic::{core_states, core_files}`, `wien2k lcore` | 517 runs: all files identical, with the same correction | Migrated except the core stress tensor (`core_corr_stress.f`) |
| `SRC_dstart` | `wienx-density`, `wienx dstart` | 110 cases (312 runs): density files and `in0_std` identical to a reference with `tau_mode` initialised and scalar math | Migrated: standard mode, `-up/-dn`, `-fft`, `-super`, `-lcore`. Not migrated: smoothing modes 1-3 of `indstart`, `LDM_L*` variants, `-half`, `-tau`, MPI |
| `SRC_lapw0`, Coulomb part (`lapw0.F` up to the exchange-correlation, `multfc`, `multsu`, `ykav`, `stern`, `sphbes`, `potfac`, `coulint`, `latgen`) | `wienx-potential`, `wienx coulomb` | 114 cases: 28.3 million numbers identical, `vcoul` byte-identical; reference on one thread with `charge.f` compiled without OpenMP | Stage 1 of 3. Not migrated: exchange-correlation, potential files, energies, EFG, forces, stress, `EECE`, `HYBR` |
| `SRC_lapw0`, exchange-correlation in the spheres (`xcpot1`, `gpointL`, `dylm`, `dfundr`, `dergl`, `suml`, `sumfac`, `srolyl`, `grans`, `cub_xc_back`, `ddotK`; `vxclm2` for LDA, PBE, PBEsol with `pbex`, `pbec`, `corlsd`, `gcor`, `xcener`, `xcpot`) | `wienx-potential::xc`, `wienx-density-functional::crystal` | 90 cases: 8.6 million numbers identical; reference on one thread without the `omp simd` directives | Stage 2a. Not migrated: spin polarization, other functionals, `EECE`/`HYBR`, Gauss-Legendre grid, `xcpot1Q`, stress |
| `SRC_lapw0`, exchange-correlation between the spheres (`xcpot3`, `setff1`, `getff1`, `pwxad4`, `pwxad5`, mesh choice of the main program) | `wienx-potential::mesh` | 62 dense and 4 vacuum cases: star coefficients within 1e-11 (largest 8.4e-13); tolerance because of the Fourier transforms (D-019) | Migrated for LDA, PBE, PBEsol without spin polarization; `.rho_min` not supported |
| `SRC_lapw0`, step function, potential files, energy (`rean0`, `rean3`, `rean4`, `setfft`, `setff2`, `getfft`, `energy`, the output part of the main program) | `wienx-potential::{step, energy, files, total}`, `wienx lapw0` | 62 dense and 4 vacuum cases: `vcoul`, `vsp` byte-identical, spheres of `r2v`, `vtotal`, `vns` identical as printed, plane waves within 1e-11; energies of 89 cases within 1e-11 relative (largest 8.7e-14) | Migrated without spin polarization |
| `SRC_lapw0`, field gradient, force term, `scf0` (`efg.f` with `EIGEN3`, `BALAN`, `ELMHES`, `ELMTRA`, `HQR2`, `BALBAK`, `NORMAL`; `workf1`; `TestPrint`) | `wienx-potential::{efg, scf}`, `wienx lapw0` | `scf0` of 72 dense and 4 vacuum cases identical except a unit of the last digit in numbers summed from plane waves; 107 field gradients and 104 force lines among them | Migrated. Missing in `lapw0` as a whole: spin polarization, other functionals, `EECE`/`HYBR`, electric field (`epot*`), stress, `output0`, MPI |
| `SRC_lapw1`, atomic part (`atpar`, `select`, `outwinb`, `rint13`, `abc`, `cbcomb`, `gaunt`, `t3j`, `t3j0`, `ph`, `atom_gaunt`, `find_nloat`, `forfhs`, the input part of `inilpw`) | `wienx-electronic-structure::lapw::{input, radial, select, gaunt, atomic}` | 159 cases identical (5.2 million numbers, printed lines); `case.nsh` byte-identical in 105 complete runs | Migrated. Missing: meta-GGA (`vtau`), orbital potentials |
| `SRC_lapw1`, basis (`latgen`, `rotdef`, `nn`, `coors`, `lopw`, `sphbes`, `dvbes1`, `ylm`, `rotate`) | `wienx-electronic-structure::lapw::{lattice, waves, special}` | 179 cases identical (94 million numbers) | Migrated. Missing: doubling of `NVEC` |
| `SRC_lapw1`, matrices (`hamilt`, `make_albl`, `make_alblH`, `hns`, `lmsort`, `dsyr2m`/`zher2m`, `rdswar`, `warpin`, `stern`, `ustphx`) | `wienx-electronic-structure::lapw::{hamiltonian, warp, element}` | 186 cases: overlap identical bit for bit, Hamiltonian within 1.1e-14 of its largest element | Migrated. Missing: `horb`, meta-GGA terms |
| `SRC_lapw1`, eigenproblem and output (`calkpt`, `seclr4` with `dscgst`/`zhcgst` and the LAPACK routines they call, `prtkpt`, `tapewf`, `prtres`, `inikpt`, `setkpt`, the main program) | `wienx-linear-algebra::interval`, `wienx-electronic-structure::lapw::run`, `wienx lapw1` | 105 complete runs: 144,016 eigenvalues within 8.8e-12 Ry, eigenvectors equivalent, files equal; Si and GaAs inside the SCF cycle of the original | Migrated without spin polarization. Own solver instead of LAPACK (D-022). Missing: `seclit` (iterative), `seclr5`, `-band`, `WFPRI`, timing lines, MPI |
| `SRC_lapw2`, Fermi energy and weights (`fermi`, `fermi_tetra`, `eord`, `eweigh`, `dos`, `efermi`, `totnos`, `efi`, `samfac`, `weight`, `tetr0`, `tetr1`, the input and the lines up to `:GMA` of the main program) | `wienx-electronic-structure::valence::{input, bands, tetrahedron, fermi}`, `wienx lapw2 -fermi` | 83 cases with ten input variants each identical byte for byte (`case.weight`, `case.scf2`) |
| `SRC_lapw2`, valence density (`latgen`, `rotdef`, `atpar`, `abc`, `harmon`, `l2main`, `lomain`, `csplit`, `psplit`, `p3splt`, `d5splt`, `f7splt`, `charge`, `fourir`, `getfft`, `stern`, `outp`, `read_vec`) | `wienx-electronic-structure::valence::{vector, lattice, atomic, matching, charge, density, interstitial, output, run}`, `wienx lapw2` | 100 cases: `case.scf2` and `case.weight` byte-identical, `case.clmval` within the tolerances of D-023; in place of the original inside the SCF cycle on Si and GaAs. Without spin polarization, forces, `QTL`/`EFG` modes |
| `SRC_mixer`, bookkeeping and straight mixing (`mixer.F` main program, `normal`, `integrn`, `setn`, `distan`, `scfana`, `stern`, `latgen`, `forcint`, `invmat`; from the GPL files `SymmCor`, `fixprecise`, `ReNorm`, and `PRATT` of `qmix9`) | `wienx-mixing::{files, cell, positions, charges, input, energy, run}`, `wienx mixer` | 100 cases, three runs each: `case.scfm`, `case.clmsum`, `case.struct` byte-identical (reference per D-025); with the four other programs inside `run_lapw` on Si and GaAs. Without semicore density, spin, density matrices; licence of the GPL-derived modules open (D-024) |
| `SRC_mixer`, multisecant scheme MSR1 (all GPL: `qmix9`, `PackValues9`, `UnPackValues9`, `GetOpts`, `WhatTrust`, `StepOK`, `PostTrust`, `stepbound8`, `WriteMetrics`, `Radial2`, `ReNorm`, `GenMat`, `EstSLam`, `ModeSwitch`, `SetDiag`, `HistBound`, `LimitDMIX8n`, `BLimTrust`, `Prediction`, `MSEC8`, `TrustStep`, `PotControl`, `StorePot`) | `wienx-mixing::multisecant::{pack, trust, state, first, pseudo, later, dense, potential, elin, blas}` | Template settings only. First step byte-identical on 100 cases; 62 recorded and 156 stress calls agree within D-026; Si and GaAs cycles as the original. Without other factors, option lines, steering files, `MSEC3`, `MSR2`, `MSR1a`; licence open (D-024) |
| `SRC/run_lapw` (the plain cycle), `SRC/x_lapw` (the Fermi energy in `case.in1` after `lapw2`), `SRC/testconv_lapw` | `wienx-scf::{cycle, in1, convergence}`, `wienx scf`, `wienx testconv` | `testconv`: 1,584 tests identical. Si and GaAs by WienX alone against unmodified WIEN2k with PRATT: same iterations, energies equal as printed in every iteration. Without spin, spin-orbit coupling, forces, parallel k-points and the other options |
| `SRC/init_lapw` (batch mode), `SRC/instgen_lapw`, the struct files written by `nn` (`struct_nn`) and `symmetry` (`struct_st`) | `wienx-init::{table, configurations, choices, decimal, edits}`, `wienx init`, `wienx-geometry::nn_report::struct_nn`, `wienx-symmetry::report::struct_st` | 139 of 162 cases: every file byte-identical to `init_lapw -b`. Without `sgroup`, `setrmt`, precision 2 and 3, spin, the interactive mode (D-027) |
| `SRC/setrmt_lapw` (all options) | `wienx-init::radii`, `wienx setrmt`, option `-setrmt` of `wienx calculate` | 647 of 647 calls: `case.struct_setrmt` byte-identical, the printed table and the `nn` output equal (`validation/compare_setrmt.py`); followed by the initialisation (`SETRMT=1 compare_init.py`): 139 of 162 cases identical in all files, 19 stopped by both, none different beyond the recorded defects |
| `SRC_sgroup` (as called by `x sgroup`: `-wi`, `-wo`, `-set-TOL`) | `wienx-sgroup::{lattice, point_group, space_group, analysis, wien, report, tables}`, `wienx sgroup`, option `-sgroup` of `wienx calculate` | 5435 cases (`validation/compare_sgroup.py`): 5103 with `case.outputsgroup` and `case.struct_sgroup` byte-identical (1,478,336 lines), 331 refused by both with the same message, 1 refused by rule where the original writes P1 with two operations (D-032); the same at tolerances 0.0001, 0.001 and 0.01 with 0 different; all 230 space groups, each found as itself from three generated structures |
| `SRC_lapw2`, mode `QTL` (`psplit` as far as it stores the charges of a state, `outp`), and `SRC_tetra` (`tetra.f`, `arbdos`, `noculc`, `ados`, `parsetext`, Gaussian and Lorentzian line shapes) | `wienx-electronic-structure::valence::{charge, output::partial_charges, run::partial_charges}`, `wienx lapw2 -qtl`; `wienx-electronic-structure::dos`, `wienx tetra`; `wienx dos` is WienX's own | `case.qtl` byte-identical in 68 of 68 files (8 cases, each spin, every `ISPLIT` from -2 to 8); the files of `tetra` in 244, 24 more but for defect D-30 | Migrated; not taken over: `ISPLIT` 15, 88, 99, cross terms (`xdos`), `case.outputt`, `-enefile`, `-rxes`, spin-orbit coupling, the help files of the parallel version |
| `SRC_spaghetti`, data part (`spag.f` without the drawing, `get_k`, `get_ei`, `cartco`, `bz_lin`, `inview`, `con_ev`), and `-band` of `x lapw1` | `wienx-electronic-structure::bands`, `wienx spaghetti`, `wienx lapw1 -band`; `wienx kpath` and `wienx bands` are WienX's own | `case.spaghetti_ene`, `case.bands.agr` byte-identical on 16 cases (232 files), all lattice types, spin, complex | Migrated, with the bands weighted by partial charges (`case.qtl` of `wienx lapw2 -band`, method `ROOT` of `fermi.F` for its head; 12 `case.qtl` and 330 files of `spaghetti` byte-identical on 8 cases); not taken over: `case.qtlmstar`, irreducible representations, PostScript (`defins`, `prtfig`, `wrtfig` and the plotting routines), `case.outputsp` |
| All others | | | Not started |

A module counts as migrated only when it compiles and passes its validation tests.

### Notes on `nn`, `symmetry` and `kgen`

The comparisons used every distinct bundled `.struct` file that both programs can read, plus the output of `validation/make_structs.py`: one crystal for each of the 98 subgroups of the cubic and 54 subgroups of the hexagonal point group, all lattice types, and wrongly grouped atoms. File headers were normalised first, because the originals cannot read some older bundled files.

`symmetry` differs from the original in these cases:

| Case | Original | Rust |
|---|---|---|
| Point groups -3 and -3m in cubic axes with the axis along [1 -1 -1] (6 structures) | Local z axis along [1 -1 1], which is not the symmetry axis | Along the symmetry axis |
| Point group 622 (2 structures) | Stops with `m missing`, incomplete `struct_st` | Works, twofold axis as local y |
| `crb2`: positions 1/3 rounded to 7 digits | Finds 8 of 12 site operations and reports an error | Finds all 12 |
| `P` cells with angles other than 90° (2 structures) | Uses a wrong lattice matrix, so it can miss symmetry | Finds the full symmetry. If its axes do not lie along the axes WIEN2k expects, both report an error for the affected atoms |

The last case can turn an input that the original accepted with low symmetry into one that is reported as inconsistent, for example a primitive cell with 60° angles entered as `P`. Use the centred lattice type, as `sgroup` suggests.

The correctness of the new axes and harmonics does not rest on the original: a test checks for all 152 subgroups that every listed harmonic is invariant in the local axes and that their number equals the group-theoretical one.

Further differences:

- `case.outputs` and `case.outputkgen` are shorter than the originals. They keep the phrases `init_lapw` searches for.
- `nn` and `symmetry` use the full-precision positions at the end of a struct file. The originals ignore them.
- `case.struct_nn` keeps the `MODE OF CALC=` label. The original drops it.
- `kgen` refuses divisions that do not fit the crystal symmetry, such as 3 4 5 for a cubic `P` cell. The original returns wrong weights.
- `kgen` cannot ask for a shift interactively. `-shift` is ignored with a message if the symmetry forbids it.

### Notes on `lstart` and `lcore`

`validation/compare_atoms.py` runs both programs for every element from H to Lr with five sets of options each. They cover the four functionals, relativistic and nonrelativistic calculations, spin-up, spin-down and nonmagnetic configurations, meshes of 381, 581, 640 and 781 points, energy and localization criteria for core states, `-sigma`, `-hdlo`, `-tau`, Watson spheres and Pratt mixing. `lcore` runs on the resulting potentials with an invented `l = 1` potential, potential shifts, printed wave functions, spin suffixes and the GLLB weights. Si, GaAs and two invented crystals with 4 and 6 different atoms are included.

Not migrated:

- **Core stress tensor.** `lcore` prints `:STR_CORE` only for nonrelativistic calculations. The Rust command prints a note instead. Use the original for stress until the stress parts of `lapw0`, `lapw1` and `lapw2` are migrated.
- The `LDMTest` switches and the finite nucleus, which the input files cannot select.

Differences from the original:

- `tsp`, `tspup`, `tspdn` and `taucor`: derivatives at the five outermost points of each orbital are correct. The original divides by the wrong radius there. For Si this changes the last points of `taucor` by a few parts in a million.
- `lcore` accepts meshes of more than 782 points. The original gives wrong energies or stops, see [NUMERICAL_ALGORITHMS.md](NUMERICAL_ALGORITHMS.md).
- An orbital that cannot be calculated is an error and no file is written. The original `lstart` goes on with the next atom.
- An atom that is not self-consistent after 350 steps gives a warning and exit code 1.
- An atom with 0 core states in `case.inc` is refused. The original skips it without counting it, so all later atoms get the wrong number.
- The table of shells shows the final decision on core or valence. With the localization criterion the original can print `T` for a p1/2, d3/2 or f5/2 shell that it then treats as valence.
- `case.outputc` is a new, shorter report with the same energies, moments and overlaps. The empty files `sptup` and `sptdn` are not written.
- With `-tau`, the title in `case.sigma` is the name of the configuration file. The original writes the name of the last file it opened.
- The original uses single-precision values for several constants in `lstart`, among them the speed of light in the exponent at the nucleus. They are kept so that results stay identical.

### Notes on `dstart`

`validation/compare_dstart.py` runs the original and the Rust command on the same input files and compares `clmsum`, `clmup`, `clmdn` (or `clmsc` with `-lcore`) and `in0_std` byte for byte. Cases: the two reference SCF cases (Si, GaAs), eleven dense crystals (eight real ones and three invented low-symmetry ones) covering the lattice types F, B, P, H, R, CXY, CXZ, CYZ and triclinic, with and without inversion, three synthetic structures of each lattice family of `make_structs.py`, and a sample of its point-group structures. Each runs without spin and for both spins, with `RKMAX` from 3 to 8 and `GMAX` from the default to 14. Variants add LM lists up to `L` = 10 at cubic sites, another order of the angular rule, `-fft` and `-lcore`.

The original could not serve as reference unchanged, for two reasons that are documented in [NUMERICAL_ALGORITHMS.md](NUMERICAL_ALGORITHMS.md):

- **`tau_mode` is never initialised.** In the gfortran build it is true, and `dstart` silently computes something else: for silicon the plane-wave coefficients differ by tens of percent from those of the intended branch and the charge is not normalised. The reference is built with `tau_mode=.false.` added to `init.F`.
- **Vector math.** gfortran calls the vector `exp` and `sin` of glibc in two loops; they differ from the scalar functions in the last bits, which changes the coefficients in the 13th digit. The reference is built with `-fno-tree-vectorize`. For silicon the Rust coefficients agree with the vectorised build to 12 digits and with the scalar build in every digit.

Differences from the original, all deliberate:

- No branch for `-tau`, `-half`, smoothing modes 1 to 3 or the `LDM_L*` files: the command stops with a message.
- A struct file whose equivalent atoms are not connected by its symmetry operations is refused with a message that names the atom, as the original does in `ROTDEF`.
- `case.outputd` is a shorter report with the same charges and labels (`:NTO`, `:NEC01`).
- Radial points and plane waves are computed on all cores (`OMP_NUM_THREADS` limits them); the files do not depend on the number of threads. Silicon takes 0.1 s instead of 0.6 s.
- Three defects of the original are copied so that files stay identical (D-17, D-19 and the incomplete ordering in `recpr.f`); they only matter for LM lists longer than the default.

### Notes on the Coulomb part of `lapw0`

`validation/compare_coulomb.py` copies the original, adds write statements for the intermediate and final numbers (17 digits) and compares them with the Rust code on the same density files.

- **Threads.** The sums over plane waves are OpenMP reductions with a guided schedule; the first scripted comparison ran the original on two threads and differed from the one-thread run in the 13th digit. The reference runs on one thread. The Rust code computes the terms on several threads and adds them in the order of the source, so its result is the one-thread result whatever the thread count.
- **SIMD reduction in `charge.f`.** After that, cubic test cases agreed and others differed by one unit in the last place of the sphere moments, growing to 1e-11 in the potential. The compensated sum in `charge.f` carries `!$omp simd reduction(+:c,sum3)`; in a program built with OpenMP gfortran sums in two interleaved lanes. `lstart`, `lcore` and `dstart` are built without OpenMP, so the same source gives a different integral there. The reference compiles `charge.f` without OpenMP; then all cases agree.
- **Signs of zero.** `case.vcoul` first differed in `-0.0` against `0.0` for plane waves that symmetry forbids. gfortran converts the real operand of a complex-real product or quotient to a complex number and uses the full formulas; the Rust code does the same (`special::zr`, `zdr`).
- **`sphbes` for order 1** writes in front of its array (defect D-20). Found by reading, confirmed with a three-line driver and with a silicon case whose LM list was cut to `0 0`: the original aborts.
- **`lapw0` has its own `latgen`, `YLM_3` and `c_kub`.** They differ from those of `dstart` in rounding (and `c_kub(7,6)` is correct here), so `wienx-potential` has its own versions and does not share `wienx-density::Cell`.

### Notes on exchange-correlation in the spheres (`xcpot1`)

`validation/compare_xc.py` prints the fitted potential and energy density at the end of `xcpot1.f` of the instrumented copy and compares them with `wienx-potential::xc::spheres`. The first run agreed on silicon; the full set of 90 cases agreed without a change to the code.

- **lapw0 has its own functional routines.** `pbex.f`, `pbec.f`, `corlsd.f`, `xcener.f` and `xcpot.f` differ from the routines of `lstart` in constants (`corlsd` uses rounded interpolation constants, `CORPBE` exact ones), in the order of operations and in the low-density rules, and results are in Rydberg. They are in `wienx-density-functional::crystal`; `gga.rs` and `lda.rs` stay as the free-atom versions.
- **Arguments changed by the callee.** `XCENER` and `XCPOT` raise their density arguments to 1e-12 and, Fortran passing by reference, the caller continues with the raised values (the spin polarization and the low-density tests that follow see them). The Rust functions take `&mut f64` for that reason.
- **`omp simd` again.** `srolyl.f` sums the harmonics and `xcpot1.f` the fit deviation under `!$omp simd reduction`. The reference has those directives removed, as for `charge.f` (DECISIONS D-017). The loop over radii is an OpenMP loop in the original and independent work in Rust; neither depends on the thread count.
- **Lebedev tables.** `tools/make_lebedev.py` converts the tables of `gpointL.f` (20 grids from 266 to 5810 points, and the order in which `GEN_OH` lists the octahedral images) into `lebedev_data.rs`, digits unchanged.
- **Cubic sites.** `SUMFAC`, `srolyl` and `cub_xc_back` each walk the LM list with the same case distinction; in Rust the list is turned once into a table of cubic harmonics (`cubic_members`). `lapw0` only checks `L` of an entry; an LM list whose cubic groups are incomplete reads beyond the list there and is refused here.
- The numbers of this part leave `lapw0` through `vsp`, `vns` and the energies; see the next notes.

### Notes on the interstitial part, the potential files and the energy

- **Two ways onto the mesh, two ways back.** `SETFF1`/`GETFF1` (density in, exchange-correlation out) map star indices through `AVEC` for orthogonal P lattices and take the coefficient of a star from its first member times the star size. `SETFFT`/`GETFFT` (total potential in, product with the step function out) use the indices directly and average over the star with conjugate phases. Both are kept as they are; for orthogonal P lattices the index maps coincide.
- **`GETFFT` leaves a partial sum** for a star with a member at or beyond half the mesh size (it jumps to the next star in the middle of the loop). Copied.
- **Sign convention.** The original transforms `ρ(K)` with `exp(−iK·r)`, which gives the function at `−r`; the step function is built with `exp(+iK·r_atom)` and conjugated before its transform so that both factors are mirrored the same way. A unit test documents this.
- **One call for everything.** `wienx_potential::potential` runs the stages in the order of the main program and returns all results; the command and the examples use it.
- **What `REAN4` overwrites.** After it, the array that held the exchange-correlation energy density holds the product of the total potential with the step function; that is what goes to `case.vns`, divided by the volume. The Rust code keeps the two apart (`MeshXc::energy`, `Potential::stepped`).
- **`KXC` with a charged cell** reuses an array that the first call of `REAN3` has changed (it zeroes the constant term). Refused in Rust.
- **Tolerance.** D-019. The sphere parts of all files are still required to be identical as printed, which the 62 cases confirm.
- **The eigenvalue routine of the field gradient** is a general one for unsymmetric matrices, 700 lines in `efg.f`. It is ported with its indices (arrays with an unused first row and column), because eigenvalue order and eigenvector scaling are printed. The atomic masses that set the nuclear radius are single-precision constants assigned to double-precision variables; the Rust table keeps them as `f32`.
- **`case.scf0`** is produced from one function that follows the order of the write statements of the main program, `xcpot1`, `xcpot3` and `workf1`. The header lines of `TestPrint` are those of the default switches.
- **`lapw0` without spin polarization is complete** except `case.output0` (a log nobody reads back) and the options listed in the table.
