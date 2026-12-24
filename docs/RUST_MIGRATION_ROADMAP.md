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

`sgroup` is not on the critical path. Its 10,500 lines of C can wait, or be replaced by an established space-group library.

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
| `ylm.f` | `wien2k-math::harmonics` | l up to 10, 6 directions, within 5e-15 | Migrated |
| `gaunt.f`, `t3j.f`, `t3j0.f` | `wien2k-math::coupling` | 5,905 coefficients, within 1e-14 | Migrated |
| `sphbes.f`, `dvbes1.f` | `wien2k-math::bessel` | Within 6e-14 for x > 0.1; 2e-10 below, where the original truncates its series | Migrated, deliberately more accurate |
| `charge.f` | `wien2k-math::mesh` | 1 to 781 points, within 1e-14. Simpson option not included | Migrated |
| `outwinb.f` | `wien2k-atomic::scalar_relativistic` | 24 cases, Z = 1, 14, 79, within 2e-12. `LDMTest` options not included | Migrated |
| `readstruct.f`, `strwri.f` | `wien2k-crystal` | Original `nn` and `symmetry` give the same results for all 24 bundled structures after a Rust rewrite | Migrated |
| All others | | | Not started |

A module counts as migrated only when it compiles and passes its validation tests.
