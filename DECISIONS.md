# Decisions

| No. | Date | Decision | Reason |
|---|---|---|---|
| D-001 | 2026-12-24 | The validated Rust programs (`nn`, `symmetry`, `kgen`, `lstart`, `lcore`) are kept as the start of the WienX engine. | They are the only code here that reproduces WIEN2k results; rewriting them would discard verified work. |
| D-002 | 2026-12-24 | No `LICENSE` file and no distribution, signing or update channel yet. The repository stays private and local. | Parts of the engine are translated from WIEN2k, whose licence forbids passing the code on and requires written permission to incorporate it. The owner states that permission exists; its terms on distribution are not known here. **Open question for the owner.** |
| D-003 | 2026-12-24 | One request function (`wienx_api::App::handle`) serves both the Tauri shell and the HTTP server. | A single contract that is tested once; no local port is needed in the desktop application. |
| D-004 | 2026-12-24 | The HTTP server binds loopback addresses only and rejects foreign web origins. | There is no authentication yet. |
| D-005 | 2026-12-24 | Application-level structures are general P1 cells in ångström; symmetry is found from the structure, never assumed. | Matches the specification ("do not assume symmetry"); avoids carrying WIEN2k's lattice-type conventions into the interface. |
| D-006 | 2026-12-24 | A CIF that names a space group without listing its operations is refused. | Without space-group tables the cell would be shown incomplete. Tables are a planned feature. |
| D-007 | 2026-12-24 | The first linear-algebra backend is a pure-Rust reference (Jacobi, Cholesky, LU). LAPACK/OpenBLAS, faer and others are evaluated before `lapw1`, against `verify::run`. | Correctness yardstick first; no FFI and no `unsafe` until a backend is needed for speed. |
| D-008 | 2026-12-24 | HDF5 is postponed until there are large arrays to store. | An abstraction without content would be an empty shell; `libhdf5` is not installed. |
| D-009 | 2026-12-24 | Bohr radius 0.529177210903 Å (CODATA 2018) for struct import, as used by WIEN2k's `nn`. | One value in both directions. |
| D-010 | 2026-12-24 | Element masses and covalent radii were typed from memory of IUPAC and Cordero et al. (2008). They affect only the density shown, close-contact warnings and drawn bonds. | To be checked against the sources before any release. **Open.** |
| D-011 | 2026-12-24 | Node.js 22.12 and npm 10.9 are installed in `~/.local/node` from the npm registry. | No system package and no administrator rights were needed. |
| D-012 | 2026-12-24 | The desktop shell always embeds the interface (`custom-protocol`); the server has `--dev-origin` for the interface's development server. | No development server inside Tauri is needed; the origin check stays strict by default. |
| D-013 | 2026-12-24 | System packages installed with the owner's authorisation: `libwebkit2gtk-4.1-dev libxdo-dev libssl-dev libayatana-appindicator3-dev librsvg2-dev pkg-config file xvfb`. | Needed to build Tauri and to start the window without a screen. |
| D-014 | 2026-12-24 | Production linear algebra uses `faer` (`wienx-faer`), Fourier transforms use `rustfft` (`wienx-fft`). The LAPACK backend (`wienx-lapack`, system OpenBLAS through FFI) is kept for cross-checks and is not linked into the applications; it is the only crate with `unsafe` code and has its own lint settings for that reason. | Both pure-Rust libraries keep the installation self-contained. Measured on the development machine (28 threads; generalized complex Hermitian problem, all eigenvectors): n = 1200: OpenBLAS 0.3.26 1.4 s, faer 1.8 s; n = 2400: 14.3 s and 7.5 s; on one thread 50 s and 30 s. Residuals and orthonormality 1e-14 for both, eigenvalues agree to 2e-13. FFT 160×160×320 forward and backward on one thread: rustfft 0.79 s, FFTW 0.64 s (measured plan) or 0.90 s (estimated plan). Not measured: real LAPW matrices, partial spectra, other machines; to be repeated when `lapw1` exists. |
| D-015 | 2026-12-24 | Reference builds used for bit-for-bit comparison are compiled with `-fno-tree-vectorize`, and `dstart` with `tau_mode` initialised. | gfortran otherwise calls vector versions of `exp` and `sin` that round differently, and the uninitialised variable changes what `dstart` computes (docs/NUMERICAL_ALGORITHMS.md D-18). |
| D-016 | 2026-12-24 | Defects of the original that affect results (D-17, D-19 in `dstart`) are copied, not fixed, until the authors have been asked. | Files stay identical to WIEN2k, which is the only available proof of correctness; the affected terms occur only for LM lists longer than the default. |

## Open questions

1. Written terms of the WIEN2k permission: may a derived Rust engine be distributed, and under which licence? (D-002)
2. The mixer of WIEN2k contains GPL code; how it may be reused is undecided (see docs/EXTERNAL_DEPENDENCIES.md).
3. Three defects found in `dstart` (uninitialised `tau_mode`, a wrong coefficient of the L = 7 cubic harmonic, a wrong index for L = 8 and 10) should be reported to the WIEN2k authors; whether WienX fixes the last two depends on their answer (D-016).
