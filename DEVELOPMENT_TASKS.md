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
| `dstart` | – |
| Linear-algebra backend evaluation; FFT backend | – |
| `lapw0`, `lapw1`, `lapw2`, `mixer`, SCF driver | backends |
| Job manager, checkpoints, HDF5 results | SCF driver |
| Check element table against IUPAC and Cordero (D-010) | – |
| Core stress tensor in `lcore` | – |
