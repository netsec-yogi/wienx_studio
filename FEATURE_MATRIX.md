# Feature matrix

The authoritative list is the table in `crates/interfaces/wienx-api/src/features.rs`; the application shows it
on the Validation page and `GET /features` returns it. This file explains the statuses and the reference.

Reference version: **WIEN2k 24.1**, built with gfortran 13.3 (`.reference/`).

| Status | Meaning |
|---|---|
| `planned` | Not started. |
| `in_development` | Being written; not usable. |
| `implemented` | Works and has tests; no comparison with a reference required for this kind of feature. |
| `implemented_not_validated` | Scientific feature that runs but lacks its reference comparison. |
| `experimental` | Usable with known gaps, labelled as such in the interface. |
| `validated` | Scientifically validated for the stated conditions (see the note of each feature). |
| `production` | Validated, documented, stable. Nothing has this status. |
| `unsupported` | Will not be provided. |

A scientific feature becomes `validated` only when its formulation is documented, the implementation is
complete for the stated scope, reference tests exist and pass, and its limits are written down
(MASTER_PROMPT.md, part 12.5).

The inventory of all 80 WIEN2k packages and their migration order is in
[docs/SOURCE_CODE_INVENTORY.md](docs/SOURCE_CODE_INVENTORY.md) and
[docs/RUST_MIGRATION_ROADMAP.md](docs/RUST_MIGRATION_ROADMAP.md).
