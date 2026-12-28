# External dependencies

## Libraries used by the source

| Library | Required | Used by |
|---|---|---|
| BLAS, LAPACK | Yes | Most programs. Bundled reference copy in `SRC_lib` |
| FFTW 3 (FFTW 2 paths remain) | Yes | `lapw0`, `lapw2`, `hf`, `nlvdw`, `nmr`, `3ddens` |
| MPI | Optional | `lapw0`, `lapw1`, `lapw2`, `lapwso`, `dstart`, `hf`, `nlvdw`, `nmr`, `3ddens` |
| ScaLAPACK, BLACS | With MPI | `lapw1`, `lapwso` |
| ELPA | Optional | `lapw1` |
| Libxc 5 or later interface | Optional | `lapw0` |
| Intel VML | Optional | `lapw0`, `lapw1`, `lapw2` and others |
| OpenMP | Optional | See the inventory |

Several packages carry private copies of LAPACK or similar code: `SRC_lapwso/zgeevx.f`, `lap_bp.f`, and `SRC_structeditor/SRC_ncmsymmetry/lapack*.f`. Rust should call one linear-algebra crate instead.

## Programs called at run time

tcsh, bc, sed, grep, Perl, ssh (parallel runs), gnuplot, Octave, Python with NumPy, Wannier90, DFT-D3, DFT-D4, XCrySDen.

## Optional programs used by WienX at run time

| Program | Used for | How | Licence | Part of the installation |
|---|---|---|---|---|
| Phonopy 2.20 or later (tested with 4.16.0; needs Python 3, numpy, spglib) | Phonon calculations (`wienx calculate -phonons`, D-063): displacements, force constants, dispersion, density of states, thermal properties, representations | Python API, called by the helper script `phonons.py` that the engine writes into the directory of the job; found by `wienx phonopy` | BSD-3-Clause (Phonopy, numpy, spglib) | No. Install it yourself, for example `python3 -m venv ~/.local/phonopy-venv && ~/.local/phonopy-venv/bin/pip install phonopy`; that place is looked at, any other Python is named by `WIENX_PHONOPY_PYTHON`. Without it everything else works and phonon calculations are refused with this advice |

Results obtained with Phonopy should cite it (A. Togo, L. Chaput, T. Tadano, I. Tanaka, J. Phys.: Condens. Matter
35, 353001 (2023); A. Togo, J. Phys. Soc. Jpn. 92, 012001 (2023)).

## Licences

### WIEN2k itself

The conditions are in the user's guide (`SRC_usersguide_html/List_Figures.html`). Two matter most here:

> "I will not incorporate any part of WIEN2k or w2web into any other program system, without prior written permission of the authors."

> "I will not supply a copy of the code to anyone for any reason whatsoever."

Ownership of the program and of copies stays with the authors. It is a site licence for the registered group.

A Rust program made by migrating WIEN2k module by module appears to fall under the first condition. This is a reading of the text, not legal advice. The project owner has stated that Prof. Blaha gave permission; see the [roadmap](RUST_MIGRATION_ROADMAP.md) for what the written version should cover.

Practical consequences now:

- Do not push `wien2k-src/`, the archive or excerpts to a public or third-party repository.
- Keep these documents private too, since they describe the code in detail.

### Third-party code inside WIEN2k

| Origin | Where | Consequence |
|---|---|---|
| GPL version 3 or later, L. D. Marks | Most `SRC_mixer` algorithm files | A Rust translation would carry the same terms, or need a separate grant |
| GPL | `nlvdw` kernel generators (Quantum ESPRESSO), `SRC_mstar`, `SRC_BerryPI`, `SRC_w2w`, some helpers | Same |
| GPL version 3, wien2wannier (J. Kuneš, P. Wissgott and others) and BerryPI (O. Rubel and others) | `overlap.rs` and `berry.rs` of `wienx-electronic-structure` follow the formulation of `SRC_w2w` (mode MMN) and the procedure of `SRC_BerryPI`; written anew, marked in their heads (D-066) | Same |
| Numerical Recipes | `matinv.f`, `indexx.f`, spline code in `nlvdw`, others | Restrictive. Replace with independent implementations |
| PORT | `SRC_mini` | Replace or confirm terms |
| LINPACK, LAPACK | Several | Permissive; replaced by libraries |

## Proposed Rust dependencies

Confirm version, upkeep and licence before adopting any of these.

| Need | Default | Optional |
|---|---|---|
| Dense linear algebra | `faer` | OpenBLAS or oneMKL through LAPACK bindings |
| FFT | `rustfft` | FFTW or MKL |
| Threads | `rayon` | |
| MPI | off | `mpi` (rsmpi), with ScaLAPACK or ELPA |
| Exchange-correlation | Native LDA and PBE first | Libxc |
| GPU | off | CUDA eigensolvers, after CPU validation |
| Errors, CLI, logs | `thiserror`, `clap`, `tracing` | |

## This machine

| Item | State |
|---|---|
| CPU and memory | 28 threads, 45 GB |
| Rust | 1.100.1 in `~/.cargo/bin`, not on the default `PATH` |
| gcc, cmake, make, git, Perl, Python 3 | Installed |
| gfortran 13.3, tcsh, bc, OpenBLAS, FFTW 3 | Installed |
| Open MPI, ScaLAPACK, ELPA, Libxc | Not installed |
| NVIDIA tools | Not found, so GPU work cannot be tested here |
