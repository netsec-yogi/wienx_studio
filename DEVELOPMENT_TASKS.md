# Development tasks

State: `done` (with evidence in STATUS.md), `doing`, `todo`, `blocked`.

## Sprint 1 (MASTER_PROMPT.md, part 19)

| No. | Task | State | Where |
|---|---|---|---|
| 1 | Git repository | done | local, no remote |
| 2 | Cargo workspace | done | `Cargo.toml`, `crates/*/*`, `apps/*` |
| 3 | Rust toolchain | done | stable 1.100; `rustfmt.toml` |
| 4 | Core types | done | `wienx-structure::model`, `wienx-core` |
| 5 | Structured errors | done | `thiserror` enums per crate; contract error codes in `wienx-api` |
| 6 | Logging | done | `tracing`; console and `logs/wienx.jsonl` in `wienx-server` |
| 7 | TOML configuration | done | `wienx-project::Settings` |
| 8 | Project metadata | done | `project.toml`, `wienx-project::Store` |
| 9 | SQLite | done | `wienx.sqlite`, schema-versioned |
| 10 | HDF5 abstraction | todo | postponed, DECISIONS D-008 |
| 11 | Structure data model | done | `wienx-structure` |
| 12 | Structure validation | done | `wienx-structure::validation` |
| 13 | Tauri application | done | `apps/wienx-desktop`; `.deb` built by `tools/package.sh` |
| 14 | React frontend | done | `frontend/` |
| 15 | Navigation shell | done | `frontend/` |
| 16 | Dashboard | done | `frontend/` |
| 17 | Project workspace | done | `frontend/` |
| 18 | 3D structure viewer | done | `frontend/` |
| 19 | CIF import | done | `wienx-structure::cif` |
| 20 | Hardware discovery | done | `wienx-resource` |
| 21 | Numerical backend interface | done | `wienx-linear-algebra` |
| 22 | Unit and integration tests | done | `cargo test --workspace`; `npm test`; `tools/e2e` |
| 23 | CI builds | todo | `tools/check.sh` runs every gate locally; no CI service is connected because the repository is local only |
| 24 | Documentation | doing | top-level documents and `docs/` |

## Backlog after v0.1

| Task | Depends on |
|---|---|
| AppImage and RPM packages; test on Debian and Rocky Linux; try on a physical display | – |
| Space-group tables: names for found groups, expansion of CIFs that list only a name | – |
| Struct export from the structure model (sphere radii as `setrmt`, lattice-type detection) | space-group tables |
| Niggli reduction before the symmetry search | – |
| `lapw0` stage 2b: exchange-correlation on the FFT mesh (`xcpot3`, `pwxad4/5`, low-density averaging); the spheres are done. FFTW cannot be matched bit for bit: agree a tolerance first | stage 2a, `wienx-fft` |
| `lapw0` stage 3: `vsp`, `vns`, `scf0`, energy terms; spin polarisation | stage 2 |
| `lapw1`, `lapw2`, `mixer`, SCF driver | `lapw0`, `wienx-faer` |
| Repeat the backend comparison on real LAPW matrices and partial spectra | `lapw1` |
| Report the `dstart` defects and D-20 (`sphbes` in `lapw0`) to the WIEN2k authors (DECISIONS open questions 3, 4) | – |
| Job manager, checkpoints, HDF5 results | SCF driver |
| Check element table against IUPAC and Cordero (D-010) | – |
| Core stress tensor in `lcore` | – |

## Notes for `lapw0`

Found while preparing the reference (2026-12-24). Stage 1 (Coulomb) is done: `wienx-potential`.

- `SRC_lapw0` has 38,000 lines in 173 files; the main program alone has 2,500 lines without the MPI branches.
  Most of the rest are functionals that the first version does not need.
- The original runs on the `dstart` density of silicon in 5.4 s on one thread and writes `vsp`, `vns` and `scf0`.
  Its definition file must contain unit 91 (`case.vtau`), or it stops at the very end after writing them.
- `COUL` in `case.in0` stops after the Coulomb part without writing a potential file, so stage 1 cannot be
  compared through files. Use a copy of the reference that prints the Coulomb potential, as was done for
  the intermediate values of `dstart`.
- Stage 1 reference: `validation/compare_coulomb.py` builds the instrumented copy. For later stages extend its
  dump rather than making a second copy. `charge.f` must stay compiled without OpenMP there (D-017).
- Still to do from the Coulomb part of the main program, for stage 3: electric field gradients (`efg.f`),
  Hellmann-Feynman forces (`fhf`), the density continuity test printed to `output0`, `VCOUL2` for the energy.
- `lapw0` and `lapw1` are built with OpenMP; compare with `OMP_NUM_THREADS=1` first. `lapw1` calls vector
  math functions (DECISIONS D-015), `lapw0` does not.
