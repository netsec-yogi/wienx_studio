# Module dependency map

## SCF data flow

```
struct -> nn -> sgroup -> symmetry -> lstart -> kgen -> dstart --> clmsum
                                                                     |
      +--------------------------------------------------------------+
      v
   lapw0 --vsp,vns--> lapw1 --vector,energy--> [lapwso] --> lapw2 --clmval--+
      |                 ^                                     |             |
      |                 +---vorb--- [orb] <--dmat-- [lapwdm] <+             v
      +-----vsp-----> lcore --------------clmcor-----------------------> mixer --> clmsum
```

Brackets mark optional steps. `mixer` also reads the accumulated `case.scf` to assemble the total energy.

## Files used by each SCF program

Unit numbers are in parentheses. Generated from `SRC/x_lapw`; spin, complex and temporary-name suffixes are removed, so some entries stand for several files. Some appear only with certain options. The complete map with conditions is in [def_units.json](def_units.json).

"Required to exist" means opened with status `old`. Files in the last column may still be inputs: `lapw1` reads `klist` this way.

| Program | Required to exist | Opened if present, or created |
|---|---|---|
| `nn` | `struct` (20) | `outputnn` (66), `nnshells` (67), `bva` (88), `struct_nn` (21), `addnn` (22) |
| `symmetry` | `struct` (20) | `outputs` (66), `in2_sy` (17), `struct_st` (21) |
| `lstart` | `struct` (20), `inst_half` (5), `inst_sigma` (5), `inst` (5) | `outputst` (3), `vsp_st` (11), `vspdn_st` (12), `sigma` (13), `inq_st` (4), `in0_st` (14), `in1_st` (15), `inc_st` (16), `in2_ls` (17), `inm_st` (18), `inm_restart_st` (19), `hdlo` (21), `rspup_half` (81), `rspdn_half` (82), `rsp_half` (83), `rsigma_half` (94), `sptup_half` (31), `sptdn_half` (32), `potup_half` (41), `potdn_half` (42), `rspup` (81), `rspdn` (82), `rsp` (83), `rsigma` (94), `sptup` (31), `sptdn` (32), `potup` (41), `potdn` (42), `tspup` (84), `tspdn` (85), `tsp` (86) |
| `kgen` | `ksym` (20), `struct` (20) | `klist` (8), `kgen` (15), `outputkgen` (66), `outputkgenhf` (10), `fbz` (22) |
| `dstart` | `in0` (14), `in2` (15), `in1` (17), `struct` (20), `inpd` (19), `pot` (81), `pot_half` (82), `tsp` (81), `rsp` (81) | `indstart` (5), `outputd` (6), `in0_std` (13), `test` (16), `r2v_half` (51), `tausum` (51), `tau` (51), `new_super.clmsum` (51), `clmsc` (51), `clmsum` (51), `new_super.clm` (51), `clm` (51), `fftstop` (4) |
| `lapw0` | `in0` (5), `clmsum` (8), `struct` (20), `innlvdw` (65) | `rhopw` (3), `inm` (4), `output0` (6), `vorbup` (7), `vtotal` (9), `vcoul` (10), `r2v` (11), `clm` (12/13), `mbjmix` (14), `r2v2` (15), `vsp` (16), `vspdn` (17), `vns` (18), `vnsdn` (19), `scf0` (21), `vrespsum` (28), `vresp` (29/30), `tausum` (38), `tau` (39/40), `eeceup` (50), `eecedn` (51), `grr` (62), `SRC_lapw0/xc_funcs.h` (63), `r2v_nonloc` (64), `vlapl` (88), `vlapldn` (89), `vtau` (91), `vtaudn` (92), `clmcor` (93), `clmcordn` (94), `taucor` (95), `taucordn` (96), `in0abp` (61/65), `inhf` (60), `in0xy` (61), `r2v_nlvdw` (66), `lmbj` (68), `r2v_half` (69), `.` (22) |
| `lapw1` | `in1` (5), `vsp` (18), `struct` (20) | `klist` (4), `output1` (6), `vector` (10), `energy` (11), `vtau` (15), `vspmgga` (17), `vns` (19), `scf1` (21), `vec` (55), `nsh` (71), `vorb` (7), `nmat_only` (72), `vector.old` (98), `storeHinv` (200/201), `nohns` (97), `ham` (12), `qvec` (3) |
| `lapwso` | `in1` (4), `inso` (5), `vector` (9), `vsp` (18), `struct` (20), `vns` (22), `energy` (54) | `outputso` (6), `scfso` (8), `vectorup` (10), `vspup` (19), `vnsup` (23), `vectorsodn` (41), `vectorso` (42), `vect1` (44), `normsodn` (45), `normsoup` (46), `energysodn` (51), `energyso` (52), `energydum` (53), `energyup` (55), `vorbdn` (11), `vorbup` (12), `vorbud` (13), `lapwsohf` (14) |
| `lapw2` | `in2` (5), `vsp` (18), `struct` (20), `indm` (25) | `nsh` (2), `in1` (3), `inso` (4), `output2` (6), `vorb` (7), `clm` (8), `vector` (10), `recprlist` (13), `kgen` (14), `qtl` (16), `weightaver` (17), `vns` (19), `scf2` (21), `rotlm` (922), `radwf` (23), `weight` (26/27), `energy` (29/30), `qdmft` (32), `oubwin` (34), `dmftsym` (231), `norm` (12), `dmat` (22), `vresp` (28), `tau` (82), `help` (31), `almblm` (24), `gllb` (35/36) |
| `lapwdm` | `indm` (5), `vsp` (18), `struct` (20) | `inso` (4), `outputdm` (6), `dmat` (7/8), `vector` (9/10), `vsp` (19), `scfdm` (21), `weight` (26), `energy` (50/51), `dmatud` (11) |
| `orb` | `inorb` (5), `struct` (20) | `outputorb` (6), `dmat` (9/10), `br1orb` (31), `br2orb` (32), `dmatud` (11), `vorbud` (12), `vorbud_old` (13), `energyup` (14), `vspup` (18), `scforbud` (21), `vorb` (12), `vorb_old` (13), `energy` (14), `vsp` (18), `scforb` (21), `eece` (50) |
| `lcore` | `inc` (5), `vsp` (8), `struct` (20) | `outputc` (6), `clmcor` (9), `vns` (19), `scfc` (21), `corewf` (29), `lcorepot` (67), `rsplcore` (83), `gllb` (35/36), `scf2` (37), `vrespcor` (28), `taucor` (82) |
| `sumpara` | `struct` (20) | `outputsum` (6), `scfdm` (8), `clmval` (17), `scf2` (21), `scf2p` (22), `dmatup` (10), `dmatdn` (11), `dmatud` (12), `dmat` (10) |
| `mixer` | `inm` (5), `inc` (7), `struct` (20), `.EDISP` (80/82), `dftd3_gradient` (81), `dftd4_gradient` (83) | `outputm` (6), `clmsum_old` (10), `clmval` (17), `clmsc` (18), `clmcor` (19), `scfm` (21), `scf` (22), `broyd1` (31), `broyd2` (32), `clmsum` (11/51), `clmup_old` (10), `clmdn_old` (60), `clmvalup` (17), `clmscup` (18), `clmcorup` (19), `clmvaldn` (47), `clmscdn` (48), `clmcordn` (49), `clmup` (51), `clmdn` (52), `dmatup` (71), `dmatdn` (72), `dmatud` (73), `dmatup_old` (74), `dmatdn_old` (75), `dmatud_old` (76), `vorbup` (71), `vorbdn` (72), `vorbud` (73), `vorbup_old` (74), `vorbdn_old` (75), `vorbud_old` (76) |
The formats most worth matching exactly are `struct`, `clmsum`, `vsp`, `vns`, `vector` and `energy`, because nearly every property program reads at least one of them.

## Shared routines have diverged

WIEN2k has a `SRC_Globals` directory, but most packages still carry their own copies of common routines. The table compares copies after removing whitespace and case.

| Unit | Purpose | Packages | Distinct versions |
|---|---|---:|---:|
| `gtfnam` | Reads the .def argument | 32 | 12 |
| `rotdef` | Rotations between equivalent atoms | 21 | 15 |
| `latgen` | Bravais matrices | 20 | 19 |
| `rotate` | Applies a rotation | 19 | 11 |
| `ylm` | Spherical harmonics | 17 | 8 |
| `cputim` | Timing | 15 | 1 |
| `charge` | Radial integration weights | 15 | 8 |
| `stern` | Stars of plane waves | 14 | 14 |
| `w2kinit` | Start-up and signals | 12 | 1 |
| `rint13` | Radial overlap integrals | 12 | 12 |
| `outwin` | Scalar-relativistic radial solver | 12 | 12 |
| `sphbes` | Spherical Bessel functions | 11 | 9 |
| `inth` | Dirac integration step | 10 | 7 |
| `inouh` | Dirac power series at the origin | 10 | 10 |
| `atpar` | Radial functions per atom | 10 | 10 |
| `t3j` | 3j symbols | 9 | 3 |
| `dvbes1` | Their derivatives | 9 | 5 |
| `dergl` | Radial derivatives | 9 | 5 |
| `ph` | Phase helper | 8 | 1 |
| `gaunt` | Gaunt coefficients | 7 | 3 |
| `diracout` | Dirac radial solution | 6 | 6 |
Merging these is a main benefit of the migration and also a main risk. Some differences are cosmetic; others may be deliberate. Each set needs a comparison before one Rust function replaces it. One known behavioural difference: `dalp.f` returns `D` in `lcore` and `D/0.8` in `lstart`.

## Build order for the Rust version

1. `struct` reader, lattice and symmetry primitives (`latgen`, `rotdef`, `rotate`, `stern`).
2. Special functions (`ylm`, `sphbes`, `dvbes1`, `gaunt`, `t3j`).
3. Radial mesh, integration and derivatives (`charge`, `dergl`, `rint13`).
4. Radial solvers: scalar-relativistic (`outwin`) and Dirac (`inouh`, `inth`, `resld`).
5. Programs, in the order given in [RUST_MIGRATION_ROADMAP.md](RUST_MIGRATION_ROADMAP.md).

`hf`, `nmr`, `telnes3` and the Wannier tools depend on a validated SCF and come last.
