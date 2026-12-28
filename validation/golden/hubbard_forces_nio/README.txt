nio.struct              a made-up tetragonal cell (5.0, 5.0, 5.2 bohr) with Ni at (0, 0, 0.02) and O at
                        (1/2, 1/2, 1/2), both free along z, as "wienx init case -sp -numk 200" left it
runsp_lapw_orb_fc.txt   WIEN2k 24.1 on it: "runsp_lapw -orb -ec 0.00001 -fc 0.5 -i 40" with U = 0.50 Ry,
                        J = 0.07 Ry on the d shell of Ni and the fully localized limit (case.inorb, case.indm
                        as validation/compare_orb.py writes them, case nio_polar of its part forces) -- the
                        lines :ENE, :EORB, :FGL and :FOR of case.scf. 21 iterations; the last three run with
                        FOR in case.in2 and print total forces, in which the term of the orbital potential
                        (forb of lapw2, "+ ORB" in case.output2up) is up to 1.28 mRy/bohr.
