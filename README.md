# WIEN2k in Rust

Early stage. Basic mathematics, the outward radial solver, `case.struct` handling and the programs `nn`, `symmetry`, `kgen`, `lstart` and `lcore` (without its stress tensor) exist. It cannot run a calculation yet. See [docs/RUST_MIGRATION_ROADMAP.md](docs/RUST_MIGRATION_ROADMAP.md) for status.

This code derives from WIEN2k under permission from its authors. Keep it private unless that permission says otherwise.

## Build and test

```
cargo test --workspace
cargo run --bin wien2k -- struct check FILE.struct
```

## Programs

Each command reads and writes the files of a case, like the program it replaces. Options are given on the command line instead of being asked for. Run `wien2k` without arguments for the full list.

```
wien2k nn CASE                    # x nn
wien2k symmetry CASE              # x symmetry
wien2k kgen CASE -n 1000 -shift   # x kgen
wien2k lstart CASE -xc PBE -ecut -6   # x lstart
wien2k lcore CASE [-up|-dn]       # x lcore
```

The exit code is 0 if all is well, 1 if the result needs attention (atoms regrouped, inconsistent symmetry) and 2 for unusable input. The `x` and `init_lapw` scripts do not call these commands yet.

## Validation scripts

| Script | Purpose |
|---|---|
| `validation/make_golden.sh` | Recomputes test values from the original Fortran routines |
| `validation/check_struct_interop.sh` | Checks that the original `nn` and `symmetry` treat Rust-written struct files the same |
| `validation/compare_nn.sh`, `compare_symmetry.py`, `compare_kgen.py` | Compare the Rust programs with the originals on every bundled structure. Add a folder to include more |
| `validation/compare_atoms.py WORKDIR` | Compares `lstart` and `lcore` with the originals for all elements, in about 30 seconds |
| `validation/make_structs.py DIR` | Writes about 500 test structures covering all point groups and lattice types |
| `validation/run_reference_case.sh` | Runs a full SCF with the original programs |

They need `../wien2k-src` (unpacked source) and all but the first and `make_structs.py` need `../wien2k-ref` (original programs built with gfortran by `build_reference.sh`).
