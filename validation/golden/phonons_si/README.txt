Phonons of silicon by finite displacements: the displaced cell in WIEN2k 24.1
==============================================================================

si.struct                       the structure (validation/reference/si/si.struct): diamond, lattice F, a = 10.2625 bohr
displacement_001.struct         the one displaced cell that Phonopy 4.16.0 asks for in the cubic cell of 8 atoms
                                (wienx calculate case -phonons 1,1,1 -init -numk 200 -red 3 -scf -ec 0.00001 -fc 0.1):
                                atom 1 moved by 0.01 angstrom along x, written by WienX with its 5 inequivalent atoms
run_lapw_displacement_001.txt   the lines :ENE of all 13 iterations and :FGL (total forces, mRy/bohr) of the last one
                                from case.scf of the original on that file:
                                    init_lapw -b -numk 50
                                    run_lapw -ec 0.00001 -fc 0.1

Made by validation/compare_phonons.py (part si). apps/wienx-cli/tests/phonons.rs compares the energy of the last
iteration as printed and the forces within 2e-5 mRy/bohr; the script found them within 1e-6 mRy/bohr.

Two things to know when making these files again:

1. (Defect D-18 of docs/NUMERICAL_ALGORITHMS.md.) dstart of WIEN2k 24.1 never sets its switch tau_mode unless the density file is one of case.tau* (SRC_dstart/init.F
   sets potential=.false. but not tau_mode). The switch then holds whatever the memory held: in about one run of six
   here dstart left out the smoothing and the normalisation of the interstitial density (no line "Normalization of
   interstitial" in case.outputd, interstitial charge 15.304557 instead of 15.162561), and the cycle took another
   path to nearly the same end (forces different by 1.6e-3 mRy/bohr). The script runs x dstart again until the line
   is there.

2. init_lapw of the original loses the block "Precise positions" of the struct file, so that the original calculates
   with the displaced coordinate rounded to 8 digits (0.12684139 for 0.12684138964640759). The energies of single
   iterations then differ from WienX's by one unit of the last digit printed (1e-8 Ry); the last one is the same.
   The sgroup step of init_lapw also stops with "duplicated atoms found" on a struct file with that block (it reads
   the block as atoms); init_lapw -b goes on without it.
