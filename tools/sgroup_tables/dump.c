#include <stdio.h>
#include <stdlib.h>
#include "type_sg.h"
#include "pgrp_dat.h"
#include "pgrp_op.h"
#include "sgrp.h"
double TOL=1e-4;
static const char *LAT[16]={"Triclinic","MonoclinicP","MonoclinicA","OrthorhombicP","OrthorhombicI","OrthorhombicC",
 "OrthorhombicA","OrthorhombicF","TetragonalP","TetragonalI","Rhombohedral","Hexagonal","CubicP","CubicI","CubicF","MonoclinicB"};
static const char *OPS[]={"ONE","C2001","C2010","C2100","C3P111","C3P1_1_1","C3P_11_1","C3P_1_11","C3M111","C3M1_1_1","C3M_11_1","C3M_1_11",
"C2110","C2101","C2011","C21_10","C2_101","C201_1","C4P001","C4P010","C4P100","C4M001","C4M010","C4M100","INV","MXY0","MX0Z","M0YZ",
"S3P111","S3P1_1_1","S3P_11_1","S3P_1_11","S3M111","S3M1_1_1","S3M_11_1","S3M_1_11","MX_XZ","M_XYX","MXY_Y","MXXZ","MXYX","MXYY",
"S4P001","S4P010","S4P100","S4M001","S4M010","S4M100",
"ONEH","C3P001H","C3M001H","C2001H","C6P001H","C6M001H","C2110H","C2100H","C2010H","C21_10H","C2120H","C2210H",
"INVH","S3P001H","S3M001H","MXY0H","S6P001H","S6M001H","MX_XZH","MX2XZH","M2XXZH","MXXZH","MX0ZH","M0YZH"};
static void num(double x){ char b[64]; int p; for(p=15;p<=17;p++){ sprintf(b,"%.*g",p,x); if(strtod(b,NULL)==x) break; } printf("%s", b); if(x==(long long)x) printf(".0"); }
static const char *up(const char *g){ static char u[4][16]; static int w; int q; char *o=u[w++%4]; for(q=0; g[q]; q++) o[q]=(g[q]>='a'&&g[q]<='z')?g[q]-32:g[q]; o[q]=0; return o; }
static void vec(const double *v){ printf("["); num(v[0]); printf(", "); num(v[1]); printf(", "); num(v[2]); printf("]"); }
#define GROUPS X(C1) X(Ci) X(C2) X(Cs) X(C2h) X(D2) X(C2v) X(D2h) X(C4) X(S4) X(C4h) X(D4) X(C4v) X(D2d) X(D2d2) X(D4h) \
 X(C3) X(C3i) X(D3) X(D32) X(C3v) X(C3v2) X(D3d) X(D3d2) X(C6) X(C3h) X(C6h) X(D6) X(C6v) X(D3h) X(D3h2) X(D6h) X(T) X(Th) X(O) X(Td) X(Oh)
int main(void){
  int i,j,k;
  printf("//! Tables of the point groups and space groups.\n//!\n//! Written by `tools/sgroup_tables` from the tables of the original program\n//! (`pgrp_op.c`, `sgrp_*.c`); not edited by hand.\n\n");
  printf("use crate::lattice::Lattice;\nuse crate::lattice::Lattice::*;\nuse crate::math::{M3, V3};\n\n");
  printf("/// Symmetry operations, numbered as in the original program.\n#[allow(missing_docs)]\npub mod op {\n");
  for(i=0;i<72;i++) printf("    pub const %s: u8 = %d;\n",OPS[i],i);
  printf("}\nuse op::*;\n\n");
  printf("/// A point group in the fixed orientation and order of the original tables.\npub struct PointGroup {\n    /// Short, full and Schoenflies names as printed.\n    pub name: &'static str,\n    /// The number of each operation.\n    pub ops: &'static [u8],\n    /// The matrix of each operation.\n    pub matrices: &'static [M3],\n    /// The space groups of this point group.\n    pub space_groups: &'static [SpaceGroup],\n}\n\n");
  printf("/// A space group: its lattice, its printed name and the translation of each operation.\npub struct SpaceGroup {\n    /// The Bravais lattice.\n    pub lattice: Lattice,\n    /// Number and name as printed.\n    pub name: &'static str,\n    /// Translation of each operation of the point group, in the conventional basis.\n    pub translations: &'static [V3],\n}\n\n");
  printf("/// Number of point groups (orientations counted separately).\npub const POINT_GROUP_COUNT: usize = %d;\n\n", NumPgrp);
  int n=0;
#define X(g) { int nop=nop_pgrp[n]; \
  printf("const %s_OPS: [u8; %d] = [", up(#g), nop); for(i=0;i<nop;i++) printf("%s%s", OPS[ind_pgrp[n][i]], i+1<nop?", ":""); printf("];\n"); \
  printf("const %s_MATRICES: [M3; %d] = [\n", up(#g), nop); \
  for(i=0;i<nop;i++){ printf("    ["); for(j=0;j<3;j++){ vec(g##_pgrp[i][j]); if(j<2) printf(", "); } printf("],\n"); } printf("];\n"); \
  printf("const %s_SPACE_GROUPS: [SpaceGroup; %d] = [\n", up(#g), N##g##_sgrp); \
  for(k=0;k<N##g##_sgrp;k++){ printf("    SpaceGroup {\n        lattice: %s,\n        name: \"%s\",\n        translations: &[\n", LAT[lat_##g##_sgrp[k]], comnt_##g##_sgrp[k]); \
    for(i=0;i<nop;i++){ printf("            "); vec(r##g##_sgrp[k][i]); printf(",\n"); } printf("        ],\n    },\n"); } printf("];\n\n"); n++; }
  GROUPS
#undef X
  printf("/// All point groups, in the order of the original program.\npub static POINT_GROUPS: [PointGroup; POINT_GROUP_COUNT] = [\n"); n=0;
#define X(g) printf("    PointGroup {\n        name: \"%s\",\n        ops: &%s_OPS,\n        matrices: &%s_MATRICES,\n        space_groups: &%s_SPACE_GROUPS,\n    },\n", name_pgrp[n], up(#g), up(#g), up(#g)); n++;
  GROUPS
#undef X
  printf("];\n\n");
  printf("/// Index of each point group in [`POINT_GROUPS`].\n#[allow(missing_docs)]\npub mod pg {\n"); n=0;
#define X(g) { char u[16]; int q; for(q=0; #g[q]; q++) u[q]=(#g[q]>='a'&&#g[q]<='z')?#g[q]-32:#g[q]; u[q]=0; printf("    pub const %s: usize = %d;\n", u, n); n++; }
  GROUPS
#undef X
  printf("}\n\n");
  printf("/// Names of the B-centred monoclinic settings written for WIEN2k, for the groups C2, Cs and C2h.\npub const MONOCLINIC_B_NAMES: [&[&str]; 3] = [\n");
  printf("    &["); for(k=0;k<NC2_sgrp;k++) printf("\"%s\", ", comnt_B_C2_sgrp[k]); printf("],\n");
  printf("    &["); for(k=0;k<NCs_sgrp;k++) printf("\"%s\", ", comnt_B_Cs_sgrp[k]); printf("],\n");
  printf("    &["); for(k=0;k<NC2h_sgrp;k++) printf("\"%s\", ", comnt_B_C2h_sgrp[k]); printf("],\n];\n");
  return 0;
}
