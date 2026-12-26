Inputs of the tests `apps/wienx-cli/tests/magnetism.rs`.

- `cr_afm.struct`: bcc chromium as a simple cubic cell with two atoms, for an antiferromagnetic calculation.
- `cr_afm.inclmcopy`: the rules that `afminput` of WIEN2k 24.1 writes for it when given the translation
  (1/2, 1/2, 1/2) as the operation between the spins.
- `fe_bcc.struct`: bcc iron, for a calculation with a fixed spin moment.

The energies in the tests are those of `runafm_lapw` and `runfsm_lapw` of WIEN2k 24.1 after the same
initialisation and with the same options.
