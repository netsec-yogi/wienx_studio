# WienX architecture

Owner of this document: the architecture role. Shared interfaces change only here and in
[API_CONTRACTS.md](API_CONTRACTS.md) first, then in code.

## Layers and the crates that exist

```
WienX Studio (frontend/, React + TypeScript)          presentation only
        │  one request function: method, path, JSON body → status, JSON body
        ▼
apps/wienx-server (HTTP, loopback)      apps/wienx-desktop (Tauri command; not built yet)
        │                                         │
        └──────────────► wienx-api ◄──────────────┘     interfaces: router, verification run, feature list
                            │
      ┌─────────────────────┼──────────────────────────┐
wienx-project  wienx-jobs  wienx-resource        wienx-structure          application / runtime / scientific
(SQLite, folders,      (/proc, /sys)             (model, validation, edit, CIF, symmetry search)
 settings)                                             │
                                              wienx-crystal, wienx-geometry      WIEN2k struct files, Bravais lattices
                                                       │
wienx-linear-algebra (contract, reference backend,    wienx-symmetry, wienx-electronic-structure,
 interval eigensolver)
wienx-faer, wienx-lapack (backends), wienx-fft         wienx-atomic, wienx-density-functional,
                                                       wienx-density, wienx-potential,          engine programs
                                                       wienx-mixing, wienx-scf                  and their cycle
                                                       │
                                              wienx-math, wienx-core              numerics, constants, Fortran I/O
```

A calculation never runs inside the application process. `wienx-jobs` gives every job a directory and starts the engine in it as a process of its own: the same executable again, with `engine` as its first word (DECISIONS D-028). The engine side of that is `wienx-workflow`, the library with all commands of the command-line program; its command `calculate` runs the initialisation and the cycle and appends one JSON line per stage, program and iteration to a file, which is all that `wienx-jobs` and the API read. `wienx-api` has no dependency on any engine crate: it turns the settings of a request into command-line options and hands them to `wienx-jobs`. A job that ended before its time is continued by starting the engine again in the same directory with `-continue` (D-035): the files of the calculation are the checkpoint.

```text
wienx-server / wienx-desktop ──► wienx-api ──► wienx-jobs ──spawns──► the same executable: `engine calculate case ...`
                                                   ▲                        │  (wienx-workflow: init, scf)
                                                   └── reads events.jsonl ◄─┘  in <data>/jobs/<id>/case/
```

`apps/wienx-cli` is `wienx-workflow` behind a `main` function. It exposes the engine programs (`nn`, `sgroup` (crate `wienx-sgroup`), `symmetry`, `kgen`, `lstart`, `lcore`, `dstart`, `coulomb`, `lapw0`, `lapw1`, `lapw2`, `mixer`), the initialisation from a struct file (`init`, with the tables and choices of `init_lapw` in the crate `wienx-init`) and the cycle over them (`scf`, with `testconv`) on the command line. The cycle is a library, `wienx-scf`: it reaches the programs through a trait and reports its progress as events, so the job manager of the application can run it without the command line.
`wienx-electronic-structure` uses `wienx-faer::interval` for the eigenproblem of `lapw1`: the method of `wienx-linear-algebra::interval`, which stays as the reference, with the expensive steps on `faer` kernels (DECISIONS D-022).

## Rules

1. **Dependencies point downwards only.** Scientific crates never depend on application, interface or
   frontend code. `wienx-api` is the only crate the transports use.
2. **The interface computes nothing scientific.** Validation, cell conversion, symmetry and every edit of a
   structure are requests. The frontend may turn fractional into Cartesian coordinates for drawing.
3. **One contract, two transports.** `App::handle` is the contract; the server and the desktop shell only pass
   requests through, so they cannot drift apart.
4. **Units are explicit.** The application layer uses ångström and degrees; the engine uses bohr, Rydberg and
   the constants of WIEN2k 24.1 (`wienx_core::constants::legacy`) so results can be compared bit for bit.
   Conversions happen in `wienx-structure::wien2k` and nowhere else.
5. **Errors are values.** Library crates return typed errors (`thiserror`); nothing panics on bad input;
   computational failures are never replaced by a default. `unsafe` is forbidden workspace-wide, with the one exception named in rule 6.
6. **Numerical libraries sit behind `wienx_linear_algebra::Backend`.** A backend is accepted only if
   `verify::run` passes for it. `wienx-faer` is the production backend; `wienx-lapack` calls the system OpenBLAS
   for cross-checks and is the one crate that contains `unsafe` code (its FFI calls). Fourier transforms sit
   behind `wienx_fft::Transform` in the same way.
7. **Stored data is versioned and checked.** SQLite and project files carry a schema number; structure files
   carry a SHA-256; writes are atomic (temporary file, flush, rename).
8. **No network by default.** The server binds loopback only and rejects requests from other web origins.
   Nothing is sent anywhere.

## Engine programs and files

The engine is being built program by program in the order of the WIEN2k SCF cycle, each reading and writing
the original file formats so that it can be compared with, and exchanged for, the original. The design of
that part is in [docs/SOFTWARE_ARCHITECTURE.md](docs/SOFTWARE_ARCHITECTURE.md) and
[docs/COMPUTATIONAL_WORKFLOW.md](docs/COMPUTATIONAL_WORKFLOW.md). When the SCF cycle is complete, the
calculation manager will drive these crates directly (no executables, no shell scripts) and store arrays in
HDF5; the legacy formats remain as import and export.

## Data directory

See the module documentation of `wienx-project` for the layout of `$WIENX_HOME`.
