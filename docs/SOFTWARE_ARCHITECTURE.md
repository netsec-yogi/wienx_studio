# Software architecture

Based on static reading of the WIEN2k 24.1 source (release 1/8/2024). File references are relative to `wien2k-src/`. Statements marked **[lit]** come from general knowledge or literature and were not traced in the source.

## Overall shape

WIEN2k is a set of independent programs, not one application. tcsh scripts run them in order, and they exchange data only through files in a case directory.

```
run_lapw, init_lapw, min_lapw ...     workflow scripts (142 *_lapw files, about 52,000 lines)
        |
x_lapw <program> [options]            writes <program>.def, then starts the program
        |
Fortran and C executables             lapw0, lapw1, lapw2, lcore, mixer ...
        |
case directory                        case.struct, case.in*, case.clmsum, case.vector ...
```

The scripts contain real logic: convergence tests, restart handling, switching between relaxation modes, and editing of input files. They must be migrated too, not only the Fortran.

## The `.def` file

Each program takes one argument, a file mapping Fortran unit numbers to file names, status, format and record length. `SRC/x_lapw` is the authoritative source of these maps. All of them are extracted in [def_units.json](def_units.json).

Several programs also read hidden control files from the case directory. The mixer alone recognises about 20 (`.pratt`, `.restart`, `.Beta` and others), and some programs look for `LDMTest` or `.machines`. These are part of the interface.

## Real and complex builds

`lapw1`, `lapw2`, `hf`, `nmr`, `optic`, `aim`, `w2w` and others are built twice. The Makefile strips a `!_REAL` or `!_COMPLEX` prefix from marked lines (`SRC_lapw1/Makefile:267-272`). The real version is used when the crystal has inversion symmetry. In Rust each pair becomes one implementation generic over the scalar type.

## Parallelism

| Level | Mechanism | Where |
|---|---|---|
| k-points and spins | Separate processes started by `*para_lapw` scripts using `.machines` | `SRC/lapw1para_lapw`, `SRC/lapw2para_lapw` |
| MPI inside a k-point | 2D block-cyclic matrices with ScaLAPACK or ELPA | `SRC_lapw1/modules.F`, `seclr4.F` |
| MPI over atoms and FFT slabs | Contiguous atom blocks; FFTW-MPI | `SRC_lapw0/modules.F:74-81`, `fft_modules.F` |
| MPI atoms x bands | Process grid | `SRC_lapw2/modules.F:102-120` |
| Threads | 284 OpenMP directive lines in total, plus threaded BLAS | mostly `lapw0`, `optic`, `lapw1`, `mixer` |

## Shared state

COMMON blocks, SAVE variables and module globals carry state between routines. `lapw2`'s Fermi code also uses an ENTRY-based allocator that stores doubles in an integer array (`SRC_lapw2/fermi.F:1256-1300`). About 8,700 GOTO statements remain across the tree. These parts need redesign from the mathematics, not line-by-line translation.

## Errors

Programs write a `<program>.error` file and empty it on success. Scripts check that file **[lit]**. Some failures only warn: `lcore` continues when a core state does not converge (`SRC_lcore/resld.f:197-203`), and `symmetry` only prints when site and group orders disagree (`SRC_symmetry/symmetry.f:262-269`). In Rust both should be typed errors.

## Proposed Rust architecture

The 18 crates from the brief are kept as the target. Dependencies point downward only.

| Layer | Crates | Legacy equivalents |
|---|---|---|
| Interface | `cli`, `visualization` | `x_lapw`, `run_lapw`, `spaghetti`, `lapw5` |
| Workflow | `scf`, `optimization` | `run_lapw`, `mixer`, `mini`, `pairhess`, `eosfit` |
| Physics | `electronic-structure`, `density-functional`, `eigenvalue`, `basis`, `atomic` | `lapw2`, `lapw0`, `lapw1`, `lapwso`, `lcore`, `lstart`, `dstart` |
| Crystal | `crystal`, `symmetry`, `geometry` | `symmetry`, `sgroup`, `kgen`, `nn` |
| I/O | `input`, `output` | All format readers and writers |
| Numerics | `linear-algebra`, `math`, `parallel` | BLAS/LAPACK, FFTW, shared units |
| Base | `core` | Constants, errors, species data |

Design rules:

- Create a crate when its first validated code arrives, not as an empty shell.
- Use typed inputs and outputs internally. Keep a `.def` reader so one Rust program can replace one legacy program in an existing run.
- Put BLAS/LAPACK, FFT, MPI and GPU behind traits, with a pure-Rust default.
- Confine `unsafe` to those backends.
- Keep GPL-derived code, if any is used, in its own crate (see [EXTERNAL_DEPENDENCIES.md](EXTERNAL_DEPENDENCIES.md)).
