ni.struct            fcc nickel, a = 6.65 bohr, as "wienx init case -sp -numk 200" left it
runsp_lapw_orb.txt   WIEN2k 24.1 on it: four times "runsp_lapw -orb -i 1" (from the second on with -NI) with
                     U = 0.50 Ry, J = 0.07 Ry on the d shell and the fully localized limit (case.inorb,
                     case.indm as validation/compare_orb.py writes them, case ni_fll) -- the lines :ENE, :DIS,
                     :EORB and :MMTOT of case.scf. The first iteration has no orbital potential.
dmatup               case.dmatup after the fourth iteration (mixed)
