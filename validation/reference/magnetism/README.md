Inputs of the tests `apps/wienx-cli/tests/magnetism.rs`.

- `cr_afm.struct`: bcc chromium as a simple cubic cell with two atoms, for an antiferromagnetic calculation.
- `cr_afm.inclmcopy`: the rules that `afminput` of WIEN2k 24.1 writes for it (and `wienx afminput` has to) when given the translation
  (1/2, 1/2, 1/2) as the operation between the spins.
- `fe_bcc.struct`: bcc iron, for a calculation with a fixed spin moment.

The energies in the tests are those of `runafm_lapw` and `runfsm_lapw` of WIEN2k 24.1 after the same
initialisation and with the same options.

Inputs of `validation/compare_afminput.sh` (rules of `afminput` against the original and against the densities
of `dstart`):

- `rutile_afm.struct`: antiferromagnetic FeF2 (rutile) in the primitive tetragonal cell; the operation between
  the spins is the fourfold screw axis `0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5`.
- `fef2_afm.struct`: the same crystal in the base-centred cell of the WIEN2k example FeF2.
- `mnte_afm.struct`: hexagonal MnTe (NiAs structure) with the moments of the two Mn layers opposed; the operation
  is the twofold screw axis `-1 0 0 0; 0 -1 0 0; 0 0 1 0.5`.
