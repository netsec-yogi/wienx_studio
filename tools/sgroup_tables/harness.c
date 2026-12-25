/* Records what the decision functions of pgrp.c answer, for the test of the Rust rule tables.
 *
 * Part 1: chk_orthorombic() and chk_monoclinic() for every lattice and every combination of
 *         operations after the identity that they look at.
 * Part 2: new_transl() for every lattice with every point group of the tables, and with random
 *         subsets of the operations of the cubic and the hexagonal holohedry.
 * Matrix elements are written times six (they are multiples of 1/6).
 *
 * Build in a copy of SRC_sgroup, without optimisation (see validation/build_sgroup_reference.sh):
 *   gcc -O0 -w -o harness harness.c -I. pgrp.c pgrp_op.c math_sg.c -lm
 *   ./harness 2>/dev/null | grep -v '^Error' > validation/golden/sgroup/decisions.txt
 * (new_transl() prints its messages itself; they are not part of the record.)                      */
#include <stdio.h>
#include <math.h>
#include "type_sg.h"
#include "pgrp_dat.h"
#include "pgrp_op.h"
#include "pgrp.h"
double TOL = 1e-4;
static void answer(int lat_new, double T[3][3]) {
  int i;
  printf(" -> %d", lat_new);
  for (i = 0; i < 9; i++) printf(" %d", (int)rint(6 * T[i / 3][i % 3]));
  printf("\n");
}
static unsigned long long state = 20261225ULL;
static unsigned rnd(unsigned n) {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return (unsigned)((state >> 33) % n);
}
static void whole(int lat, int nop, int *ind, double Ttrcl[3][3]) {
  int i, given[48], lat_new = -1, failed;
  double T[3][3];
  for (i = 0; i < nop; i++) given[i] = ind[i];
  failed = new_transl(lat, nop, ind, Ttrcl, &lat_new, T);
  printf("\nn %d %d", lat, nop);
  for (i = 0; i < nop; i++) printf(" %d", given[i]);
  if (failed) printf(" -> none\n"); else answer(lat_new, T);
}
int main(void) {
  int lat, nop, a, b, c, g, i, k, lat_new, ind[48];
  double T[3][3], Ttrcl[3][3] = {{1, 2, 3}, {4, 5, 6}, {7, 8, 10}};
  for (lat = 0; lat < 15; lat++)
    for (nop = 4; nop <= 8; nop += 4)
      for (a = 0; a < 72; a++) for (b = 0; b < 72; b++) for (c = 0; c < 72; c++) {
        for (i = 0; i < 48; i++) ind[i] = 0;
        ind[1] = a; ind[2] = b; ind[3] = c;
        if (chk_orthorombic(lat, nop, ind, &lat_new, T)) { printf("o %d %d %d %d %d", lat, nop, a, b, c); answer(lat_new, T); }
      }
  for (lat = 0; lat < 15; lat++)
    for (nop = 2; nop <= 4; nop += 2)
      for (a = 0; a < 72; a++) {
        for (i = 0; i < 48; i++) ind[i] = 0;
        ind[1] = a;
        if (chk_monoclinic(lat, nop, ind, &lat_new, T)) { printf("m %d %d %d", lat, nop, a); answer(lat_new, T); }
      }
  for (lat = 0; lat < 15; lat++)
    for (g = 0; g < NumPgrp; g++) {
      nop = nop_pgrp[g];
      for (i = 0; i < nop; i++) ind[i] = ind_pgrp[g][i];
      whole(lat, nop, ind, Ttrcl);
    }
  for (k = 0; k < 6000; k++) {
    static const int sizes[10] = {1, 2, 3, 4, 6, 8, 12, 16, 24, 48};
    int from = rnd(2) ? NOh : ND6h, pool[48], n = nop_pgrp[from];
    lat = rnd(15);
    nop = sizes[rnd(10)];
    if (nop > n) nop = n;
    for (i = 0; i < n; i++) pool[i] = ind_pgrp[from][i];
    ind[0] = pool[0];
    for (i = 1; i < nop; i++) { int j = i + rnd(n - i), t = pool[i]; pool[i] = pool[j]; pool[j] = t; ind[i] = pool[i]; }
    whole(lat, nop, ind, Ttrcl);
  }
  return 0;
}
