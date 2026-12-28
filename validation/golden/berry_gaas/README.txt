GaAs (lattice F, a = 10.68 bohr, spheres 2.2 bohr) with As moved from x = 0.25 to 0.255: a crystal without
inversion and with a polarization that the three reciprocal vectors do not share.

gaas_moved.struct   the structure, before the initialisation
berrypi_k222.txt    what BerryPI (version of Nov 17, 2023, in WIEN2k 24.1) prints for it with the phases wrapped
                    to (-pi, pi], after init_lapw -b -numk 30, run_lapw -ec 0.00001 -cc 0.0001 and
                    berrypi -k 2 2 2 (w2w of wien2wannier for the overlaps)

Used by apps/wienx-cli/tests/berry.rs, which runs the whole chain with WienX. The denser mesh 4 4 4 and the
comparison on the files of the original are in validation/compare_berry.py.
