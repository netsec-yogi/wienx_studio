# WIEN2k in Rust

Early stage. Only basic mathematics, the outward radial solver and `case.struct` handling exist. It cannot run a calculation yet. See [docs/RUST_MIGRATION_ROADMAP.md](docs/RUST_MIGRATION_ROADMAP.md) for status.

This code derives from WIEN2k under permission from its authors. Keep it private unless that permission says otherwise.

## Build and test

```
cargo test --workspace
cargo run --bin wien2k -- struct check FILE.struct
```

## Validation scripts

| Script | Purpose |
|---|---|
| `validation/make_golden.sh` | Recomputes test values from the original Fortran routines |
| `validation/check_struct_interop.sh` | Checks that the original `nn` and `symmetry` treat Rust-written struct files the same |
| `validation/run_reference_case.sh` | Runs a full SCF with the original programs |

They need `../wien2k-src` (unpacked source) and the last two need `../wien2k-ref` (original programs built with gfortran by `build_reference.sh`).
