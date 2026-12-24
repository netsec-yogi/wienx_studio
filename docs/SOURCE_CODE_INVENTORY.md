# Source code inventory

Source: `WIEN2k_24.1.tar`, SHA-256 `15ccceea0fe64c2bb94b3e7252c36537c04c8fd7c0ae46367e837cedb5402713`, version string `WIEN2k_24.1 (Release 1/8/2024)`. The archive is unmodified. It was unpacked into `wien2k-src/`, which is set read-only.

## Totals

| Item | Amount |
|---|---:|
| Files after unpacking | 6,739 (506 MB) |
| Fortran code lines, excluding bundled BLAS/LAPACK | about 299,000 |
| of which SCF core (table below, excluding `sgroup` and `vecpratt`) | about 112,000 |
| C lines in `sgroup` | about 10,500 |
| tcsh, Perl, Bash and Python scripts named `*_lapw` | 142 files, about 52,000 lines |

"Code lines" excludes blanks and comments. The Fortran figures still include duplicated helpers, embedded LAPACK copies and unused files. For example, 5,500 lines of `SRC_lapw0` are one angular-grid table, repeated in `SRC_clminter`.

## Languages

| Language | Used for |
|---|---|
| Fortran (free-form `.f`, preprocessed `.F`, `.frc`, `.f90`) | All main computation |
| C | `sgroup`, `reformat`, signal and system helpers |
| tcsh | Almost all workflow scripts |
| Perl | w2web interface, elastic-constant scripts |
| Python | BerryPI, some utilities |
| Octave | `structeditor` |

`.f` files are free-form despite the extension; the gfortran options include `-ffree-form`.

## Packages

### SCF core: 122,769 lines

| Package | Purpose | Files | Code lines | Routines | GOTO | Parallel |
|---|---|---:|---:|---:|---:|---|
| `SRC_lapw0` | Coulomb and XC potential, energies, EFG, stress | 143 | 27,032 | 329 | 347 | MPI, OpenMP |
| `SRC_lapw1` | Hamiltonian, overlap, diagonalization | 108 | 17,034 | 202 | 212 | MPI, OpenMP |
| `SRC_lapw2` | Fermi level, valence density, forces, stress | 103 | 14,199 | 219 | 245 | MPI, OpenMP |
| `SRC_lapwso` | Spin-orbit coupling | 64 | 11,905 | 157 | 218 | MPI, OpenMP |
| `SRC_mixer` | Mixing, total energy, atom moves | 91 | 10,580 | 150 | 169 | OpenMP |
| `SRC_sgroup` | Space-group search (C) | 15 | 9,684 | 0 | 0 |  |
| `SRC_dstart` | Superposed starting density | 56 | 6,012 | 152 | 245 | MPI, OpenMP |
| `SRC_nn` | Neighbours, sphere overlap, bond-valence sums | 12 | 4,616 | 8 | 45 |  |
| `SRC_lapwdm` | Density matrix | 59 | 4,504 | 86 | 90 |  |
| `SRC_lcore` | Core states | 34 | 3,864 | 79 | 236 | OpenMP |
| `SRC_lstart` | Free-atom Dirac SCF, writes default inputs | 41 | 3,318 | 52 | 154 |  |
| `SRC_symmetry` | Symmetry operations, site groups, LM lists | 27 | 3,306 | 30 | 169 |  |
| `SRC_kgen` | k-mesh and tetrahedra | 25 | 2,269 | 25 | 129 |  |
| `SRC_orb` | DFT+U and other orbital potentials | 22 | 2,199 | 23 | 54 |  |
| `SRC_sumpara` | Sums k-parallel results | 12 | 1,596 | 12 | 47 | OpenMP |
| `SRC_vecpratt` | Prepares old eigenvectors for iterative runs | 3 | 651 | 16 | 18 |  |

### Advanced functionals: 18,952 lines

| Package | Purpose | Files | Code lines | Routines | GOTO | Parallel |
|---|---|---:|---:|---:|---:|---|
| `SRC_hf` | Hartree-Fock, screened hybrids, KLI/Slater | 107 | 12,718 | 148 | 108 | MPI, OpenMP |
| `SRC_nlvdw` | Nonlocal van der Waals | 52 | 5,534 | 116 | 157 | MPI, OpenMP |
| `SRC_sumhfpara` | Sums k-parallel hf results | 5 | 700 | 5 | 7 |  |

### Structure, relaxation, elasticity: 44,293 lines

| Package | Purpose | Files | Code lines | Routines | GOTO | Parallel |
|---|---|---:|---:|---:|---:|---|
| `SRC_mini` | Structure minimization | 73 | 7,271 | 92 | 507 |  |
| `SRC_clminter` | Interpolates densities to a new mesh | 7 | 6,415 | 46 | 37 | OpenMP |
| `SRC_symmetso` | Symmetry with spin-orbit | 58 | 6,412 | 74 | 245 |  |
| `SRC_eosfit6` | Multi-parameter lattice fit | 5 | 4,494 | 60 | 561 |  |
| `SRC_pairhess` | Starting Hessian, struct converters | 39 | 4,325 | 48 | 117 |  |
| `SRC_IRelast` | Elastic constants, general | 24 | 4,230 | 40 | 153 |  |
| `SRC_elast` | Elastic constants, cubic | 31 | 3,278 | 61 | 180 |  |
| `SRC_spacegroup` | Space-group positions | 1 | 1,728 | 38 | 91 |  |
| `SRC_afminput` | AFM input generation | 2 | 1,366 | 15 | 90 |  |
| `SRC_clmcopy` | Copies densities for AFM cases | 9 | 1,189 | 23 | 37 |  |
| `SRC_eosfit` | Equation of state | 3 | 969 | 14 | 65 |  |
| `SRC_phonon` | Phonon symmetry conversion | 2 | 884 | 9 | 6 |  |
| `SRC_supercell` | Supercells | 1 | 556 | 6 | 10 |  |
| `SRC_optimize` | Volume and c/a series | 1 | 402 | 2 | 12 |  |
| `SRC_2DRoptimize` | Two-dimensional lattice optimization | 2 | 390 | 2 | 7 |  |
| `SRC_clmaddsub` | Adds and subtracts densities | 5 | 250 | 5 | 12 | OpenMP |
| `SRC_afmsim` | AFM helper | 2 | 134 | 1 | 2 |  |

### Properties and spectroscopy: 72,857 lines

| Package | Purpose | Files | Code lines | Routines | GOTO | Parallel |
|---|---|---:|---:|---:|---:|---|
| `SRC_nmr` | NMR shielding | 126 | 13,234 | 232 | 87 | MPI |
| `SRC_telnes3` | Electron energy-loss spectra | 134 | 11,475 | 253 | 303 |  |
| `SRC_aim` | Bader analysis | 63 | 9,703 | 132 | 394 | OpenMP |
| `SRC_optic` | Momentum matrix elements | 31 | 4,476 | 45 | 64 | OpenMP |
| `SRC_qtl` | Partial charges in local axes | 49 | 4,228 | 67 | 78 |  |
| `SRC_3ddens` | Density on a 3D grid | 26 | 3,837 | 71 | 105 | MPI, OpenMP |
| `SRC_lapw3` | Structure factors | 28 | 3,012 | 49 | 156 | OpenMP |
| `SRC_spaghetti` | Band plots | 25 | 2,980 | 33 | 83 |  |
| `SRC_joint` | Dielectric tensor | 25 | 2,774 | 33 | 139 |  |
| `SRC_irrep` | Band symmetry labels | 29 | 2,630 | 29 | 122 |  |
| `SRC_pes` | Photoelectron spectra | 19 | 2,489 | 45 | 42 |  |
| `SRC_lapw7` | Wave functions on a grid | 27 | 2,059 | 28 | 34 |  |
| `SRC_txspec` | X-ray spectra | 24 | 1,844 | 30 | 159 |  |
| `SRC_rendos` | Renormalized partial DOS | 14 | 1,643 | 32 | 34 |  |
| `SRC_lapw5` | Density on a plane | 27 | 1,633 | 32 | 52 |  |
| `SRC_mstar` | Effective masses | 11 | 981 | 11 | 6 | OpenMP |
| `SRC_tetra` | DOS | 11 | 956 | 17 | 28 |  |
| `SRC_broadening` | Broadening | 8 | 651 | 8 | 19 |  |
| `SRC_fsgen` | Fermi-surface meshes | 7 | 570 | 2 | 7 |  |
| `SRC_kram` | Kramers-Kronig | 9 | 538 | 11 | 16 |  |
| `SRC_dipan` | Dipolar anisotropy | 1 | 520 | 3 | 20 |  |
| `SRC_lorentz` | Broadening | 5 | 228 | 5 | 13 |  |
| `SRC_filtvec` | Filters vector files | 3 | 207 | 3 | 4 |  |
| `SRC_initxspec` | X-ray setup | 6 | 189 | 6 | 15 |  |
| `SRC_BerryPI` | Berry phase, polarization (Python) | 0 | 0 | 0 | 0 |  |

### Wannier: 5,017 lines

| Package | Purpose | Files | Code lines | Routines | GOTO | Parallel |
|---|---|---:|---:|---:|---:|---|
| `SRC_w2w` | Wannier90 interface | 5 | 3,507 | 104 | 20 |  |
| `SRC_wplot` | Wannier plots | 3 | 1,510 | 26 | 4 |  |

### Tools and support: 81,734 lines

| Package | Purpose | Files | Code lines | Routines | GOTO | Parallel |
|---|---|---:|---:|---:|---:|---|
| `SRC_lib` | Reference BLAS/LAPACK copies | 151 | 36,922 | 312 | 528 |  |
| `SRC_structeditor` | Octave structure editor with bundled programs | 76 | 25,708 | 319 | 709 |  |
| `SRC_cif2struct` | CIF import | 13 | 7,724 | 100 | 392 |  |
| `SRC_trig` | Assorted conversion tools | 32 | 5,397 | 89 | 105 |  |
| `SRC_Tmaker` | Not yet examined | 1 | 2,153 | 39 | 90 |  |
| `SRC_balsac-utils` | Structure plot formats | 5 | 1,811 | 19 | 25 |  |
| `SRC_animxsf` | Animated structures | 8 | 899 | 14 | 27 |  |
| `SRC_Globals` | Shared helper units | 8 | 752 | 37 | 7 | OpenMP |
| `SRC_arrows` | Force and displacement arrows | 4 | 346 | 4 | 14 |  |
| `SRC_reformat` | Grid reformatting (C) | 1 | 22 | 0 | 0 |  |
Not counted: `SRC` (scripts and PDF guide), `SRC_w2web` (web interface), `SRC_usersguide_html`, `SRC_templates`, `example_struct_files`.

## Material useful for validation

- `example_struct_files/`: 24 structures, including silicon, GaAs, Al2O3 and YBa2Cu3O7.
- `SRC_elast/example-MgO/`: inputs, intermediate files and converged results for 15 MgO cells (three deformation types, five strains each). The unstrained case ends at -548.936804 Ry. The WIEN2k version that produced them is not recorded here, so treat them as a guide, not as 24.1 reference values.
- `SRC_lapw7/example/GaAs/`: density and inputs.

## Leftovers to ignore

Precompiled files are mixed into the source, among them `SRC_lapw0/lapw0_mpi`, `lapw0_C`, `lapw0_O`, `SRC_lapwso/lapwso_mpi` and 32-bit tools. Their origin is unknown and they should not be used as references. There are also many `.orig` and `.old` files, version-specific copies (`libxc.F_libxc5.0`), and unused sources such as `SRC_lapw1/hamilt_new.F` and `SRC_lcore/hfsd_new.f`.

## Regenerating

From `wien2k-rs/`:

```
python3 -I tools/analyze_source.py ../wien2k-src docs/source_inventory.json
python3 -I tools/def_units.py ../wien2k-src/SRC/x_lapw docs/def_units.json
```

The analyser uses pattern matching, not a compiler. It counts both sides of every `#ifdef`.
