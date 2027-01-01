//! The engine programs of WienX on the files of a case in the current directory.
//!
//! [`run`] takes the words of a command line. The command-line program `wienx` is nothing but this
//! function, and the applications call it in a process of its own for every calculation
//! (`wienx-jobs`), so a calculation has its own directory, memory and life time.

mod bands;
mod calculate;
mod dos;
mod estimate;
mod hubbard;
mod init;
mod optics;
mod phonons;
mod polarization;
mod positions;
mod programs;
mod spectra;
mod spheres;
mod volume;

use std::process::ExitCode;
use wienx_core::{Error, Result};
use wienx_crystal::Structure;

const USAGE: &str = "usage:
  wienx struct check FILE...       validate case.struct files
  wienx struct format FILE         print the file in standard WIEN2k layout
  wienx struct expand FILE [-elements]
                                    print the structure as the application writes a struct file: the whole
                                    conventional cell as lattice P (or H), every atom on its own, all sphere
                                    radii 2.0 bohr (to be set with wienx setrmt); with -elements the atoms
                                    are named by their element alone, the form wienx sgroup needs to find
                                    equivalent atoms (atoms with different names stay different)
  wienx nn CASE [-factor F] [-dlimit D] [-dstmax D] [-add] [-first]
                                    neighbours, sphere overlaps, equivalence of atoms
                                    reads CASE.struct, writes CASE.outputnn, CASE.nnshells
                                    and, if atoms are grouped wrongly, CASE.struct_nn
  wienx setrmt CASE [-r PERCENT] [-orig] [-a NAME:RMT,NAME:RMT,...]
                                    sphere radii from the distances to the nearest neighbours (setrmt_lapw):
                                    runs nn, then gives all atoms of an element the same radius; -r reduces
                                    them, -orig uses the older rule, -a sets the given radii instead
                                    reads CASE.struct, writes CASE.struct_setrmt (and the files of nn)
  wienx sgroup CASE [-tol T] [-exact]
                                    space group and conventional cell of the structure (sgroup):
                                    true translations, Bravais lattice, equivalent atoms, standard setting;
                                    T is the tolerance for lengths and positions (default 0.00001)
                                    reads CASE.struct, writes CASE.outputsgroup, CASE.struct_sgroup
                                    -exact (not in WIEN2k): for positions that are rounded, such as 0.3333 for
                                    1/3. The group is found with tolerance T (take about four times the
                                    rounding, 0.0002 for four decimals), atoms are moved onto their sites and
                                    the cell gets the shape of its lattice; both files are then those of
                                    sgroup with its usual tolerance for that exact structure
  wienx symmetry CASE              space group, site symmetries, local axes, lattice harmonics
                                    reads CASE.struct, writes CASE.outputs, CASE.struct_st, CASE.in2_sy
  wienx kgen CASE (-n N | -div N1 N2 N3 | -dk D) [-shift] [-fbz] [-so] [-hf]
                                    k-points and tetrahedra for N points in the whole zone, given
                                    divisions, or a spacing in 1/bohr
                                    -so uses CASE.ksym if present, without adding inversion
                                    reads CASE.struct, writes CASE.klist, CASE.kgen, CASE.outputkgen
                                    and with -hf CASE.outputkgenhf
  wienx lstart CASE [-xc PBE|LDA|WC|PBESOL] [-ecut E] [-tau] [-sigma] [-half] [-hdlo]
                                    free atoms: starting densities and templates of the input files
                                    core states lie below E (default -6 Ry), or have a fraction E > 0.9 of
                                    their charge in the sphere
                                    reads CASE.struct, CASE.inst; writes CASE.outputst, rsp*, vsp*_st, pot*,
                                    sigma, rsigma, in0_st, in1_st, in2_ls, inc_st, inm_st, inm_restart_st,
                                    inq_st, and with -tau tsp*
  wienx lcore CASE [-up|-dn] [-tau] [-vresp [-gllb|-deltagllb]]
                                    core states in the potential of the crystal
                                    reads CASE.struct, CASE.inc, CASE.vsp, CASE.vns (and CASE.scf2 for GLLB),
                                    writes CASE.scfc, CASE.clmcor, CASE.rsplcore, CASE.lcorepot, CASE.corewf,
                                    CASE.outputc, with -tau CASE.taucor, with -vresp CASE.vrespcor
                                    -up and -dn add this suffix to all names except struct and inc
  wienx dstart CASE [-up|-dn] [-fft] [-super] [-lcore]
                                    starting density of the crystal from the free-atom densities
                                    reads CASE.struct, CASE.in0, CASE.in1[c], CASE.in2[c], CASE.rsp[up|dn]
                                    (with -lcore CASE.rsplcore), and CASE.indstart if present;
                                    writes CASE.clmsum (clmup, clmdn; with -super new_super.clm*; with
                                    -lcore CASE.clmsc*), CASE.in0_std, CASE.outputd
                                    -fft only determines the FFT mesh and writes CASE.in0_std
  wienx lapw0 CASE                  potential from the density: Coulomb potential, exchange and
                                    correlation (LDA, PBE, PBEsol), electric field gradients, the density
                                    integral of the total energy
                                    reads CASE.struct, CASE.clmsum, CASE.in0, CASE.inm
                                    writes CASE.vsp, CASE.vns, CASE.scf0, and CASE.vcoul, CASE.r2v,
                                    CASE.vtotal (these three always, whether CASE.in0 says R2V or NR2V)
                                    spin-polarized if CASE.clmup and CASE.clmdn are there and not empty:
                                    then CASE.vspup, CASE.vspdn, CASE.vnsup, CASE.vnsdn, CASE.r2vdn and
                                    CASE.vtotaldn in place of CASE.vsp and CASE.vns
                                    not available: other functionals, EECE/HYBR, electric and magnetic
                                    fields, stress, CASE.output0
  wienx coulomb CASE                only the Coulomb potential of lapw0: writes CASE.vcoul
  wienx lapw1 CASE [-c] [-nohns] [-up|-dn] [-band] [-de E] [-orb]
                                    eigenvalues and eigenvectors of every k-point; -c for structures without
                                    inversion symmetry; -up or -dn for one spin of a spin-polarized
                                    calculation: reads CASE.vspup, CASE.vnsup and writes CASE.energyup,
                                    CASE.vectorup, CASE.scf1up, CASE.nshup, CASE.output1up (or dn)
                                    several k-points at the same time: one for each thread (OMP_NUM_THREADS,
                                    else the cores of the machine) while their matrices fit into half of
                                    the free memory; the files do not depend on it
                                    -de E: eigenvalues up to E Ry above the Fermi energy, in place of the
                                    limit in the last line of CASE.in1 (as changed there for empty bands)
                                    -orb (with -up or -dn): the orbital potential CASE.vorbup (or dn) of
                                    wienx orb is added to the Hamiltonian, if the file is there and not
                                    empty; the energy file then has the mark of the original (-99) in its
                                    head. Not with a high-derivative local orbital on such a shell
                                    reads CASE.struct, CASE.in1 (-c: CASE.in1c), CASE.vsp, CASE.vns, CASE.klist
                                    writes CASE.energy, CASE.vector, CASE.scf1, CASE.nsh, CASE.output1
                                    (without the lines on memory and timing)
                                    not available: orbital potentials, meta-GGA, iterative diagonalization,
                                    printed wave functions (WFPRI), MPI
                                    -band: the k-points of CASE.klist_band (a path through the Brillouin
                                    zone) instead of CASE.klist; run it after the cycle has converged, and
                                    lapw1 without -band again before the cycle continues
  wienx spaghetti CASE [-up|-dn]    band structure along the path: reads CASE.insp, CASE.struct and
                                    CASE.output1 of lapw1 -band; writes CASE.spaghetti_ene (k, distance
                                    along the path, energy for every band) and CASE.bands.agr (xmgrace)
                                    with atoms in the last lines of CASE.insp (atom, column of CASE.qtl,
                                    size [, power]) the points get a size from the partial charges of
                                    CASE.qtl of lapw2 -band (fat bands)
                                    with CASE.irrep of irrep also CASE.spaghetti_links: for every
                                    eigenvalue of every k-point (both counted from 1) the eigenvalue of the
                                    next k-point that the band goes on as, by the compatibility of the
                                    irreducible representations as the original draws its lines
                                    not available: the charges of CASE.qtlmstar (a negative atom), the
                                    PostScript drawing, CASE.outputsp
  wienx irrep CASE [-up|-dn]        irreducible representations of the eigenstates: reads CASE.struct and
                                    CASE.vector of lapw1 (complex eigenvectors if CASE.in1c exists); writes
                                    CASE.irrep (point group of every k-point, its classes, the
                                    representations of every level) and CASE.outputir (character tables,
                                    characters of every level), as the program of WIEN2k
                                    k-points on the surface of the zone of a crystal with screw axes or
                                    glide planes can be left without names, as in the original
                                    not available: eigenvectors with spin-orbit coupling (double groups)
  wienx tetra CASE [-up|-dn] [-mesh NAME]
                                    densities of states: reads CASE.int (energy mesh, method, the columns
                                    wanted, sums), CASE.kgen and CASE.qtl of lapw2 -qtl (CASE.klist for the
                                    weights if a line shape is used); writes CASE.dos1, CASE.dos1ev (seven
                                    columns a file, then dos2, ...), CASE.dossum, CASE.dossumev
                                    -mesh NAME: CASE.kgen_NAME, CASE.klist_NAME and CASE.qtl_NAME instead
                                    (wienx dos -numk leaves them with the name dos)
                                    not available: CASE.outputt, -enefile, -rxes, cross terms (xdos)
  wienx kpath CASE [-points N] [-lattice] [-corners 'NAME x y z, NAME x y z | NAME x y z, ...']
                                    writes CASE.klist_band: about N k-points (100) on a path through the
                                    Brillouin zone, with steps of about the same length on every line
                                    without -corners the usual path of the lattice: cubic F (W L GAMMA X W K),
                                    cubic B (GAMMA H N GAMMA P), H (GAMMA M K GAMMA A L H A | L M | K H),
                                    cubic P (R GAMMA X M GAMMA), tetragonal P (GAMMA X M GAMMA Z R A Z),
                                    orthorhombic P (GAMMA X S Y GAMMA Z U R T Z | Y T | U X | S R; X, Y, Z
                                    on the axes of the file);
                                    for the other lattices (B and F that are not cubic, CXY, CXZ, CYZ, R,
                                    monoclinic P and CXZ) the paths of Setyawan and Curtarolo (2010), whose
                                    corners follow the cell and are rounded to 1/1000 of a reciprocal
                                    vector; for a triclinic cell the lines from GAMMA to the seven other
                                    points that are their own inverse, named by the axes of the file
                                    for a crystal of lower symmetry than its lattice (a cubic one without
                                    fourfold axes such as pyrite, a cell with lengths that happen to be
                                    equal) the lines follow that the
                                    lattice does not tell from lines of the path but that are other lines
                                    for the crystal, by the operations of CASE.struct and E(k) = E(-k); a
                                    corner of them that is an image of a corner bears its name with a ';
                                    -lattice leaves them out
                                    -corners: coordinates as in CASE.klist (fractions such as 1/3 or 0.25;
                                    for F, B and C lattices in the reciprocal vectors of the conventional
                                    cell); '|' where the path jumps
  wienx bands CASE [-points N] [-lattice] [-corners '...'] [-klist] [-insp] [-emin E] [-emax E] [-orb]
                   [-atom N[,M...] [-part total|s|p|d|f|HEADING] [-size S]]
                                    the band structure of a converged calculation in one step: the path (as
                                    kpath; -klist keeps CASE.klist_band), CASE.insp with the Fermi energy of
                                    CASE.scf and the range -emin..-emax in eV around it (-14..8; -insp keeps
                                    the file), lapw1 -band and spaghetti for each spin; -orb: lapw1 with the
                                    orbital potential of a calculation with Hubbard U (CASE.vorbup, dn)
                                    writes CASE.spaghetti_ene, CASE.bands.agr (spin-polarized:
                                    spaghettiup_ene, bandsup.agr and dn), CASE.output1_band and
                                    CASE.bands.json (distances, ticks and energies for a plot)
                                    also irrep for each spin: CASE.irrep, CASE.outputir and
                                    CASE.spaghetti_links stay, and the plot joins the eigenvalues by the
                                    symmetry of the states; where irrep or the compatibility tables give
                                    up, a warning says so and they are joined in the order of their energy
                                    -atom: bands weighted by the partial charge of these inequivalent atoms
                                    (also lapw2 -band; CASE.qtl of the path is kept as CASE.qtl_band); -part:
                                    which part (total; or a heading of the atom's list in CASE.qtl such as
                                    PX or DZ2), -size: the factor of spaghetti for the size of a point (0.2)
                                    CASE.energy, CASE.vector and the other files of lapw1 for the k-mesh
                                    are set aside and brought back: the cycle can continue afterwards
  wienx dos CASE [-emin E] [-emax E] [-step E] [-smooth E] [-int] [-numk N [-shift] [-de E]] [-orb]
                                    the densities of states of a converged calculation in one step: for each
                                    spin lapw2 -qtl and tetra, with a CASE.int for the total and the total, s,
                                    p and d parts of every atom (only the totals of the atoms if there are
                                    more than 12) between -emin and -emax in eV around the Fermi energy
                                    (-14..8), in steps of -step eV (0.027), smoothed with a Gaussian of
                                    -smooth eV (0.04); -int keeps CASE.int
                                    writes CASE.qtl, CASE.dos1, CASE.dos1ev, ... (spin-polarized: with up
                                    and dn) and CASE.dos.json (energies and densities for a plot)
                                    uses the eigenvectors of the k-mesh of the cycle, or with -numk N a
                                    mesh of its own of N k-points in the whole zone (kgen, -shift: shifted;
                                    lapw1 on it): its files are CASE.klist_dos, CASE.kgen_dos, CASE.qtl_dos,
                                    those of the mesh of the cycle stay as they are; -orb: lapw1 on that
                                    mesh with the orbital potential of a calculation with Hubbard U
                                    tetra ends a curve where the highest band that every k-point has begins;
                                    on a mesh of its own lapw1 therefore runs again with eigenvalues 1.5 Ry
                                    further up (at most three times) while the curves would end below -emax;
                                    -de E: instead once, up to E Ry above the Fermi energy
  wienx spheres CASE [-sgroup | -exact T] [-setrmt] [-rmt ATOM:ELEMENT:RMT,...] [-nn F]
                                    the spheres a calculation with these choices would start with: after
                                    sgroup if asked for, with the radii of the file or those of setrmt
                                    (-setrmt), and with radii given by hand for single inequivalent atoms
                                    (-rmt 1:Si:2.10,2:O:1.60: number in the struct file, element as a check
                                    of the number, bohr). Runs nn as x nn of WIEN2k with the factor F
                                    (2: neighbours up to F times the nearest distance) and prints one line
                                    of JSON: every atom with its radius, the radius setrmt would choose,
                                    its neighbours, its coordination, the distance between its sphere and
                                    the nearest, the pairs that overlap, and the output of nn. nn sets no
                                    radius; overlapping spheres are reported, not changed. Meant for a
                                    copy of the struct file (it writes the files of sgroup, setrmt and nn)
  wienx kmesh CASE [-sgroup | -exact T] (-numk N | -numk 0 N1 N2 N3 | -numk -1 SPACING) [-nokshift]
                                    the k-mesh a calculation with these choices would get: runs the steps of
                                    the initialisation that fix it (sgroup if asked for, nn, symmetry, kgen)
                                    and prints one line of JSON with the divisions, the k-points of the
                                    whole Brillouin zone and of the irreducible wedge, and whether the mesh
                                    is shifted; changes the files of CASE, so use a copy of the struct file
  wienx optimize CASE -volumes P1,P2,...
                                    the struct files of a series of volumes (x optimize, choice 1): for every
                                    change P of the volume in per cent CASE_vol_P.struct (the name of the
                                    original, such as si_vol___-5.00.struct) with a, b and c scaled at
                                    constant ratios; CASE_initial.struct is the template, made from
                                    CASE.struct if it is not there. The series is run by wienx calculate
                                    -volumes
  wienx optimize CASE -coa P1,P2,...
                                    the struct files of a series of ratios c/a at constant volume (x
                                    optimize, choice 2): for every change P of c/a in per cent
                                    CASE_coa_P.struct with b = a, the files of the original (which holds
                                    a*b*c and c/a in single precision: at a change of 0 the lattice
                                    parameters are those given to seven digits). For hexagonal,
                                    rhombohedral and tetragonal lattices; the original does not test the
                                    lattice. The series is run by wienx calculate -coa; the other choices
                                    of x optimize (b/a, several parameters at once) are not available
  wienx optimize CASE -volumes P1,P2,... -coa Q1,Q2,...
                                    the struct files of every volume at every ratio (x optimize, choice
                                    8): CASE_v+c_P_Q.struct, such as mg_v+c___-3.00___2.00.struct
  wienx parabolfit CASE             the harmonic surface in two lattice parameters (parabolfit_lapw -t 2
                                    with eosfit6) fitted to the energies in CASE.ene (one per line, Ry)
                                    and the lattice parameters a and c in CASE.latparam (bohr): found
                                    directly as the least-squares solution, where eosfit6 iterates within
                                    4 % of the lowest point. Three and four parameters are not available
  wienx eosfit CASE [-eos 2|3]      the Birch-Murnaghan equation of state (third order, or second with B'=4)
                                    fitted to the volumes (bohr^3) and energies (Ry) in CASE.vol; writes
                                    CASE.outputeos. The bulk modulus is in GPa with 1 Ry/bohr^3 = 14710.5 GPa
                                    (x eosfit: 14703.6, so its B is 0.05 % smaller). Murnaghan, Vinet and
                                    the other forms of x eosfit are not available
  wienx lapwso CASE [-c] [-up]      spin-orbit coupling in second variation (x lapwso): the eigenstates of
                                    lapw1 of both spins are the basis; -up for a spin-polarized calculation
                                    (CASE.vspup, CASE.vspdn and the files of lapw1 -up and -dn), -c is
                                    accepted (the vectors say whether they are complex)
                                    reads CASE.struct, CASE.inso, CASE.in1 (CASE.in1c if that is the one
                                    there), CASE.vsp, CASE.energy, CASE.vector
                                    writes CASE.vectorso (CASE.vectorsoup) and CASE.vectorsodn, the two spin
                                    components of every state, CASE.energyso (CASE.energysoup),
                                    CASE.energysodn, CASE.energydum, CASE.normsoup and CASE.normsodn (the
                                    share of each spin in every state), CASE.outputso, CASE.scfso
                                    without WFFIL in CASE.inso: eigenvalues only (computed with the whole
                                    matrix; the original leaves the plane waves out then, defect D-39)
                                    not available: relativistic local orbitals (p 1/2), -orb, -hf
  wienx lapw2 CASE [-c] [-fermi] [-qtl] [-band] [-up|-dn] [-so] [-orb]
                                    Fermi energy and weights by the tetrahedron method (TETRA) or with a Fermi
                                    function (TEMP, TEMPS), and the valence density (TOT); -fermi or FERMI in
                                    CASE.in2: only the first part
                                    -up or -dn for one spin of a spin-polarized calculation: the Fermi energy
                                    from CASE.energyup and CASE.energydn together, then CASE.vspup,
                                    CASE.vectorup -> CASE.scf2up, CASE.weightup, CASE.clmvalup (or dn)
                                    the inequivalent atoms side by side, one for each thread
                                    -orb (with -up or -dn): also the density matrix of the shells named in
                                    CASE.indm (CASE.indmc with -c), symmetrized as the original does it:
                                    written to CASE.dmatup (or dn) and to CASE.scf2up; not with -so
                                    (OMP_NUM_THREADS, else the cores); the files do not depend on it
                                    reads CASE.struct, CASE.in2 (-c: CASE.in2c), CASE.energy, CASE.kgen, and for
                                    the density CASE.in1 (-c: CASE.in1c), CASE.vsp, CASE.vector
                                    writes CASE.scf2, CASE.weight, CASE.clmval
                                    -qtl (or QTL in CASE.in2): instead of the density the charge of every
                                    state in the spheres by angular momentum, split as ISPLIT of CASE.struct
                                    says -> CASE.qtl (CASE.qtlup, CASE.qtldn), what tetra reads; the other
                                    files stay as they are
                                    -band (as x lapw2 -band -qtl): the same for the k-points of a path, after
                                    lapw1 -band (for both spins of a spin-polarized case); the Fermi energy
                                    in the head of the file is found by counting states (ROOT)
                                    -so (as x lapw2 -c -so): the density of the states of lapwso, from
                                    CASE.in2c, CASE.energyso, CASE.vectorso (with -up or -dn: energysoup,
                                    vectorsoup and normsoup, or dn), CASE.energydum; without spin
                                    polarization one spin component stands for both; not with -qtl or -band
                                    FOR in CASE.in2 instead of TOT: also the valence part of the forces on
                                    the atoms, lines :FVA and :FSU of CASE.scf2 (mRy/bohr, in the local
                                    coordinates of the atoms); reads also CASE.vns and CASE.nsh, the
                                    matrix elements that lapw1 leaves; with -orb also CASE.vorbup (or dn),
                                    the orbital potential that lapw1 -orb had: its term is part of the
                                    force (refused for a shell with a local orbital); not with -so
                                    not available: GAUSS, ROOT, ALL; EFG, CASE.output2, ISPLIT 15, 88 and 99
  wienx mixer CASE [-orb]           the density for the next iteration and the total energy, by straight
                                    mixing (PRATT in CASE.inm) or the multisecant scheme MSR1 with the
                                    settings of the template (factor 0.20)
                                    -orb (spin-polarized): the density matrices CASE.dmatup and CASE.dmatdn
                                    are mixed together with the density, from CASE.dmatup_old and
                                    CASE.dmatdn_old, and written back; the energies :EORB of the orbital
                                    potential are added to the total energy
                                    the forces on the atoms, if lapw0 printed its part (:FHF): lines :FOR
                                    (local coordinates), :FGL (those of the cell) and :FCHECK (their sum
                                    over the cell), mRy/bohr; total forces if lapw2 ran with FOR, else
                                    partial ones without the valence part
                                    reads CASE.struct, CASE.inm, CASE.inc, CASE.scf, CASE.clmval, and if present
                                    CASE.clmcor, CASE.clmsc (added to the valence density; with the file
                                    .lcore it holds the superposed core densities), CASE.clmsum_old; for MSR1 also
                                    CASE.in1 (CASE.in1c without inversion) and its state CASE.broyd*, with
                                    the files .BLim and .Restart that a restart from a converged density
                                    leaves for the next call
                                    spin-polarized if CASE.clmvalup is there and not empty: reads
                                    CASE.clmvalup, CASE.clmvaldn, CASE.clmcorup, CASE.clmcordn (CASE.clmscup,
                                    CASE.clmscdn), CASE.clmup_old, CASE.clmdn_old, CASE.incup and CASE.incdn
                                    if both are there, and writes CASE.clmup, CASE.clmdn with CASE.clmsum,
                                    the charges of each spin and the magnetic moments
                                    writes CASE.clmsum, CASE.scfm, and CASE.struct when its positions get the
                                    block of precise positions; for MSR1 its state CASE.broyd* and, from
                                    the second step on, the first line of CASE.in1 (CASE.in1c)
                                    not available: MSEC3 and the other schemes, the options of MSR1 in
                                    CASE.inm (spin flips among them), the files that steer single steps
                                    (.pratt, .msec and so on), the options DMSYMM and PosDMAT for density
                                    matrices, moving atoms
  wienx orb CASE -up|-dn            the orbital potential of LDA+U for one spin (x orb): from CASE.inorb
                                    (nmod 1: U and J in Ry for the shells named; double counting nsic 0
                                    around the mean field, 1 fully localized limit, 2 mean field Hubbard)
                                    and the density matrices CASE.dmatup and CASE.dmatdn of lapw2 -orb;
                                    writes CASE.vorbup and CASE.scforbup (or dn) with the energy :EORB
                                    not available: nmod 2 and 3 (orbital polarization, external field),
                                    -ud (the part between the spins, for spin-orbit coupling)
  wienx w2w CASE [-c] [-up|-dn] [-lmax N]
                                    the overlaps between the states of neighbouring k-points (w2w of
                                    wien2wannier, mode MMN): from CASE.inwf (bands and LJMAX), CASE.nnkp
                                    (the pairs of k-points), CASE.in1, CASE.vsp and CASE.vector of a
                                    mesh over the whole zone; writes CASE.mmn. -lmax: the largest l of
                                    the states in the spheres (5, as w2w). Not available: the
                                    projections CASE.amn, spin-orbit coupling
  wienx berry CASE -k N1 N2 N3 [-c] [-sp] [-lmax N] [-ljmax N]
                                    Berry phases of the occupied bands and the polarization (as BerryPI):
                                    from CASE.vector (-sp: vectorup and vectordn) of the whole mesh
                                    N1 x N2 x N3 without shift (kgen -fbz -div N1 N2 N3, then lapw1),
                                    CASE.in1, CASE.in2, CASE.inc, CASE.vsp. Prints the phases along the
                                    reciprocal vectors of the primitive cell and the polarization of
                                    electrons and ions in C/m2, writes CASE.berry (JSON). Only an
                                    insulator has a polarization, and only its change between two
                                    structures means something. Not with spin-orbit coupling
  wienx optic CASE [-c] [-up|-dn]
                                    momentum matrix elements between the bands (optic): from CASE.inop (k-points,
                                    energy window, columns), CASE.vector, CASE.in1, CASE.vsp; writes CASE.symmat
                                    (products, symmetrized), CASE.mat_diag and with ON in CASE.inop the complex
                                    elements CASE.mommat2. Between a local orbital and the functions of the angular
                                    momentum below it the terms are complete here; optic of WIEN2k 24.1 leaves
                                    some out (-as-wien2k leaves them out too, for comparisons). Not with spin-orbit
                                    coupling, no XMCD
  wienx joint CASE [-up|-dn] [-as-wien2k]
                                    imaginary part of the dielectric function by the tetrahedron method (joint,
                                    switch 4): from CASE.injoint, CASE.symmat, CASE.weight (lapw2 -fermi),
                                    CASE.kgen; writes CASE.joint. With switch 6 or 7 of CASE.injoint the
                                    plasma frequency of a metal from CASE.mat_diag (7: band by band), printed
                                    and written to CASE.outputjoint, and the Drude term for the damping of
                                    CASE.injoint in CASE.joint and CASE.sigma_intra; for one spin the squares
                                    of the two add up. -as-wien2k: the conductivity of CASE.sigma_intra as
                                    WIEN2k 24.1 writes it (in eV too large by 185). The other switches are
                                    not available
  wienx kram CASE [-up|-dn] [-as-wien2k]
                                    Kramers-Kronig transform (kram): from CASE.inkram (broadening, shift) and
                                    CASE.joint; writes CASE.epsilon, .sigmak, .absorp, .eloss, .refraction,
                                    .reflectivity, .sumrules, and prints the static limit. With the third
                                    line of CASE.inkram 1 the Drude term of a metal is added: a plasma
                                    frequency and a damping for every column on lines 4 and 5. -as-wien2k:
                                    the absorption coefficient without the Drude term, as WIEN2k 24.1 writes
                                    it with broadening
  wienx epsilon CASE [-k N] [-de E] [-finer M] [-orb]
                                    the dielectric tensor of the electrons at zero frequency for a converged
                                    insulator: lapw1 on N k-points of the whole zone (default 5000) with the
                                    states up to E Ry above the Fermi energy (default 4), lapw2 -fermi, the
                                    matrix elements between full and empty bands, the tetrahedron method and
                                    the Kramers-Kronig relation without broadening. Prints the tensor, writes
                                    CASE.epsilon0.json. Independent particles in the bands of the functional:
                                    no local fields, no excitons. -finer M (2 to 15): the transitions are
                                    summed on a mesh M times finer along each reciprocal vector, with the
                                    bands and matrix elements between the N k-points from k.p (see wienx
                                    optics). The files of the k-mesh of the cycle are put back afterwards.
                                    Not for a metal, not with spin-orbit coupling
  wienx optics CASE -numk N [-de E] [-gamma G] [-shift S] [-drude D] [-refine M] [-finer M] [-orb]
                                    the optical spectra of a converged calculation: as wienx epsilon on N
                                    k-points of the whole zone (nothing is assumed for N), then joint and
                                    kram with the Lorentzian broadening G in eV (default 0.1) and the shift
                                    S in eV of the transitions (scissors operator, default none, not for a
                                    metal). Writes CASE.joint, the seven files of kram and CASE.optics.json:
                                    dielectric function, conductivity, absorption, loss function, refraction
                                    and reflectivity, complete up to E Ry (default 4). Spin up and down are
                                    summed. For a metal the plasma frequency along x, y, z is calculated
                                    (as joint with switch 6; the squares of the spins added) and reported.
                                    It is summed on a mesh of its own, M times finer along each reciprocal
                                    vector, whose bands come from the momentum elements of the nearest of
                                    the N k-points (k.p, with what the states left out do fitted to the
                                    eigenvalues of the neighbouring k-points); without -refine as fine as
                                    0.015 1/bohr, with -refine 1 on the N k-points themselves. -finer M
                                    (2 to 15) sums the transitions between the bands on such a mesh too, M
                                    times finer than the N k-points: all states of a k-point, 1 Ry more
                                    than E, make the bands and the matrix elements beside it, the Fermi
                                    energy and the occupations are those of the finer mesh. How far the
                                    bands of k.p miss the eigenvalues of the neighbouring k-points is
                                    reported; beyond 7 mRy (root mean square) more k-points are asked for.
                                    The curves hold the transitions between the bands only unless -drude D gives
                                    the damping of the Drude term in eV (0.001 to 5), which is not calculated.
                                    The files of the k-mesh of the cycle are put back afterwards. Not with
                                    spin-orbit coupling
  wienx phonopy                     whether Phonopy is found on this machine and which: one line of JSON
                                    (the Python named by WIENX_PHONOPY_PYTHON, that of the command
                                    phonopy, python3, ~/.local/phonopy-venv/bin/python, in this order)
  wienx spectra <case> [-width THZ] [-laser NM [-temperature K]]
                                    the infrared and the Raman spectrum of the phonon calculation in this
                                    directory (case.phonons.json with -born or -raman), one line of JSON:
                                    every line as a Lorentzian of the full width at half maximum THZ
                                    (0.15), which is chosen and not calculated. With -laser the Raman
                                    activities become the intensities of the Stokes lines for light of
                                    that wavelength at K kelvin (300), relative to the strongest line.
                                    Nothing is written
  wienx afminput CASE [-find | -shift X,Y,Z | -op \"R R R T; R R R T; R R R T\"]
                                    the rules CASE.inclmcopy_st for an antiferromagnet (afminput): the atoms
                                    that change places between the spins and the lattice harmonics that
                                    change sign, from CASE.struct, the harmonics of CASE.clmup and the
                                    operation that turns spin up into spin down. The operation is found from
                                    CASE.struct_supergroup, the struct file of the structure without moments,
                                    if that has more operations; if it has as many, the operation is a
                                    translation and is given with -shift (bcc Cr: -shift 0.5,0.5,0.5);
                                    without that file the whole operation is given with -op, three lines of
                                    a rotation in lattice coordinates and a translation. With -find, or
                                    with no option and no CASE.struct_supergroup, the operation is looked
                                    for: an operation of the lattice that turns every atom into an atom of
                                    its kind whose density of spin down (CASE.clmdn) is its own density of
                                    spin up
                                    CASE.inclmcopy is written too if it is not there yet
  wienx clmcopy CASE [-sum]         in an antiferromagnet, spin down from spin up (clmcopy): CASE.clmvaldn from
                                    CASE.clmvalup, or with -sum CASE.clmdn from CASE.clmup, and CASE.scf2dn
                                    from CASE.scf2up, by the rules of CASE.inclmcopy (the atoms that change
                                    places, the harmonics that change sign, the operation between the spins)
                                    the phases of the plane waves are kept in double precision (the original
                                    rounds them to single precision)
                                    not available: -vresp, -tau, density matrices (CASE.dmatup)
  wienx struct_afm_check CASE       whether the operation of CASE.inclmcopy turns the atoms of each pair into
                                    each other (struct_afm_check): writes CASE.outputstruct_afm_check and
                                    CASE.struct_afm_check, the structure with the positions made so; ends
                                    with 1 if a position had to be changed
  wienx instgen CASE [-up | -dn | -nm | -ask LETTERS]
                                    the atomic configurations CASE.inst from CASE.struct (instgen_lapw):
                                    all atoms with their moment up (default), down, or without a moment;
                                    -ask LETTERS: one letter for each atom of the struct file, u, d or n
                                    (the answers to the questions of instgen_lapw -ask)
  wienx init CASE [-prec 0|1|2|3[n]] [-numk N | -numk 0 N1 N2 N3 | -numk -1 DK] [-nometal] [-vxc NAME|N]
             [-ecut RY] [-rkmax X] [-lvns L] [-lmax L] [-gmax G] [-fftfac F] [-fft N1 N2 N3] [-autofft]
             [-mix X] [-fermit RY] [-fermits RY] [-nokshift] [-hdlo] [-nohdlo] [-sp] [-moments LETTERS]
             [-red X] [-rmt ATOM:ELEMENT:RMT,...] [-nn F]
                                    the initialisation of a calculation from CASE.struct alone (init_lapw in
                                    batch mode with instgen_lapw): nn, symmetry, atomic configurations,
                                    lstart, the inputs of the cycle with the choices of the precision,
                                    kgen and dstart; then: wienx scf CASE
                                    -sp: a spin-polarized calculation (init_lapw -sp): also the starting
                                    densities of both spins, CASE.clmup and CASE.clmdn, from the moments
                                    of the atomic configurations in CASE.inst
                                    -moments LETTERS: CASE.inst with a moment up (u), down (d) or none (n)
                                    for each atom of the struct file in its order, as wienx instgen -ask
                                    writes it, for an antiferromagnetic start (-moments ud); without it an
                                    existing CASE.inst is used, else all moments are up
                                    -prec 2 and 3: denser meshes and larger cutoffs, high-derivative local
                                    orbitals (unless -nohdlo); spheres above 2.35 bohr are set to 2.35, and
                                    the core limit is lowered until no core charge leaks out of a sphere
                                    -red X: first the sphere radii of wienx setrmt, X per cent below
                                    touching spheres, or with X = Si:2.0,O:1.6 the radii named
                                    not available: sgroup (it changes no file in batch mode), -nodstart,
                                    the day file
  wienx scf CASE [-ec RY] [-cc E] [-fc MRY] [-i N] [-NI] [-sp] [-fsm M | -afm] [-orb]
                                    the self-consistent field cycle (run_lapw): lapw0, lapw1, lapw2, lcore and
                                    mixer in turn (with the file .lcore, which the initialisation leaves when
                                    core charge leaks out of a sphere, also dstart -lcore after lcore) until the total energy (-ec, default 0.0001 Ry; not tested
                                    if only -cc is given) and the charge distance (-cc, default not tested)
                                    have settled, at most N iterations (default 40); a file .stop next to
                                    the case ends the run after the current iteration
                                    CASE.broyd* of an earlier run are removed first, unless -NI is given
                                    -fc MRY: also the forces have to settle (run_lapw -fc), in mRy/bohr:
                                    once energy and charge have converged, the partial forces of the last
                                    three iterations are compared; when they agree within MRY, lapw2
                                    calculates the valence part (FOR in CASE.in2) and the run ends with
                                    total forces in CASE.scf. With -fc and without -ec the energy is not
                                    tested (-ec 0.0001 beside it tests it). Needs an atom with a free
                                    coordinate; not with spin-orbit coupling
                                    spin-polarized (runsp_lapw) if CASE.clmup and CASE.clmdn are there and
                                    not empty: lapw1, lapw2 and lcore run for each spin; -sp insists on it
                                    and stops if the two densities are missing
                                    -fsm M: the spin moment of the cell is kept at M Bohr magnetons
                                    (runfsm_lapw -m M): lapw2 runs for each spin with a number of electrons
                                    of its own (CASE.in2up, CASE.in2dn: that of CASE.in2 plus and minus M) and
                                    finds a Fermi energy of its own; CASE.in2 is kept as CASE.in2_fsm
                                    -afm: an antiferromagnet whose spin down follows from spin up by a
                                    symmetry operation (runafm_lapw): lapw1 and lapw2 run for spin up only,
                                    clmcopy makes the density of spin down after lapw2 and after the mixer;
                                    needs CASE.inclmcopy; first struct_afm_check, whose positions replace
                                    those of CASE.struct if they differ
                                    -orb: with an orbital potential (runsp_lapw -orb), spin-polarized: orb
                                    for each spin after lapw0, lapw1 with the potential, lapw2 with the
                                    density matrices, which the mixer mixes; needs CASE.inorb and CASE.indm
                                    (CASE.indmc). In the first iteration there is no density matrix yet
                                    and orb is left out. Not with -fc, -fsm or -afm
                                    adds to CASE.scf, writes CASE.dayfile and the files of the five programs
                                    not available: everything the five programs refuse (mixing schemes
                                    other than PRATT and MSR1, ...), spin-orbit coupling, k-points in
                                    parallel, the other options of run_lapw
  wienx calculate CASE [-events FILE] [-continue] [-sgroup | -exact T] [-setrmt] [-afm OPERATION]
                  [-volumes P1,P2,... [-eos 2|3] [-refine N] [-vtol PERCENT]]
                  [-coa P1,P2,... [-refine N] [-ctol PERCENT]]
                  [-positions bfgs|lbfgs|cg [-fmax MRY] [-steps N] [-maxstep BOHR] [-fix A1,A2,...]
                   [-fixz Z1,Z2]]
                  [-hubbard ATOM:L:U:J;... [-dc fll|amf|hmf]]
                  [-phonons N1,N2,N3 [-displacement ANGSTROM] [-qmesh M1,M2,M3] [-tmax KELVIN]
                   [-born K1,K2,K3 [-epsilon E | EX,EY,EZ | nine numbers | calculated
                   [-epsilon-k N] [-epsilon-de E]]]
                   [-raman N [-raman-de E] [-raman-finer M]] [-at-once N]]
                  [-init OPTIONS...] [-scf OPTIONS...] [-bands OPTIONS...] [-dos OPTIONS...]
                  [-optics OPTIONS...]
  wienx calculate CASE [-events FILE] -post [-hubbard ...] [-bands OPTIONS...] [-dos OPTIONS...]
                  [-optics OPTIONS...]
                                    a whole calculation from CASE.struct: with -sgroup first the conventional
                                    cell and the equivalent atoms of wienx sgroup (-exact T: of wienx sgroup
                                    -tol T -exact), with -setrmt the sphere
                                    radii of wienx setrmt (the file given is kept as CASE.struct_given), then
                                    wienx init with its options, then
                                    wienx scf with its options (-afm OPERATION: wienx afminput in between,
                                    with the translation X,Y,Z, the rows \"R R R T; R R R T; R R R T\" or the
                                    word auto for an operation that the program finds, and
                                    wienx scf -afm); FILE receives one JSON object per line for
                                    every stage, program and iteration (what the application shows of a job),
                                    and after the initialisation the memory wienx estimate expects.
                                    -continue goes on with a calculation that ended before its time, as
                                    run_lapw started again does: an initialisation that had finished is kept
                                    (else everything starts again from CASE.struct_given), the cycle starts
                                    from the density of the last finished iteration, and FILE is continued.
                                    -bands: after a cycle that converged the band structure, as wienx bands
                                    with these options; a path that cannot be made (a lattice without a usual
                                    path and no -corners) is refused right after the initialisation.
                                    -dos: after that the densities of states, as wienx dos with these options.
                                    -optics: after that the optical spectra, as wienx optics with these
                                    options (-numk N is needed); not with spin-orbit coupling.
                                    -post: only -bands, -dos and -optics, for a calculation that has converged; no
                                    initialisation and no iteration, FILE is continued.
                                    The history of the mixer is kept (as with -NI) if the cycle had ended by
                                    itself, stopped by .stop or out of iterations; else it starts anew
                                    -volumes: the equation of state. After the initialisation the cycle
                                    runs once for every change of the volume (per cent, at constant a:b:c;
                                    struct files as wienx optimize), each from a new starting density
                                    (dstart), with sphere radii, k-mesh and plane-wave limits as initialised;
                                    CASE.scf and the densities of a volume are kept as CASE_vol_P.*. Then
                                    the Birch-Murnaghan form of order -eos (default 3) is fitted and, at
                                    most -refine times (default 1), the volume of its minimum is calculated
                                    too, unless the volume calculated last lies within -vtol per cent of
                                    it (default 0.1). Writes CASE.vol and CASE.outputeos; CASE is left at
                                    the volume calculated last, where -bands and -dos then apply. Spheres
                                    that would overlap at the smallest volume are refused before the first
                                    cycle; a cycle that does not converge ends the series
                                    -coa: the ratio c/a at constant volume, run in the same way for every
                                    change of c/a (per cent; struct files as wienx optimize -coa, kept
                                    with CASE.scf and the densities as CASE_coa_P.*), for hexagonal,
                                    rhombohedral and tetragonal lattices. Then a polynomial is fitted to
                                    the energies against the change (degree 4 as eplot_lapw -t coa, or the
                                    number of ratios less one if that is smaller) and, at most -refine
                                    times (default 1), the ratio of its minimum is calculated too, unless
                                    the ratio calculated last lies within -ctol per cent of it (default
                                    0.1). Writes CASE.outputcoa; the k-mesh is that of the ratio given.
                                    -volumes and -coa together: every volume at every ratio (x optimize,
                                    choice 8; at least 3 of each, at most 81 calculations; files
                                    CASE_v+c_P_Q.*). The harmonic surface of parabolfit_lapw -t 2 and
                                    eosfit6, E = x1 + x2(a-x3)^2 + x4(c-x5)^2 + x6(a-x3)(c-x5), is fitted
                                    to the energies and, at most -refine times, its minimum is calculated
                                    too, unless the point calculated last lies within -vtol of its volume
                                    and -ctol of its ratio. Writes CASE.ene and CASE.latparam (the input
                                    of eosfit6) and CASE.outputvc. The surface has no odd or higher
                                    terms: it holds in a narrow range around the minimum. Not with -eos.
                                    With -positions the positions are optimized at every point of a
                                    series, from those given; NAME_relaxed.struct keeps the result. A
                                    grid needs a large enough -rkmax: with too few plane waves their
                                    number jumps from point to point, and the energies with it
                                    -positions: the atomic positions are optimized at fixed cell (in place
                                    of min_lapw and mini of WIEN2k, with steps of its own). Every geometry
                                    is a cycle that ends with total forces (wienx scf -fc, with half of
                                    -fmax and 1 mRy/bohr at most, and -ec 0.0001, unless -scf names
                                    -fc, -ec or -cc), from a new starting density (dstart) after the
                                    first. The atoms then move by the method named, BFGS, L-BFGS or
                                    conjugate gradients, no atom farther than -maxstep (default 0.2 bohr;
                                    a step that would let spheres overlap is halved), until the largest
                                    force on an atom is below -fmax (default 2 mRy/bohr = 0.0514 eV/A) or
                                    -steps geometries (default 40) are used up. The symmetry is kept:
                                    equivalent atoms move together. With no atom held, the mean of the
                                    forces over all atoms of the cell is taken off before they are
                                    followed and judged (it is their error, and along a polar axis it
                                    would push the whole crystal; if it is larger than -fmax, a warning
                                    says that the forces are not known that well). -fix: inequivalent atoms that stay,
                                    numbers from 1; -fixz: every atom with z of the struct file between
                                    Z1 and Z2. Writes CASE_start.struct (the positions given),
                                    CASE.scf_geometries (CASE.scf of the geometries before the last) and
                                    CASE.outputmin (a table); CASE.struct holds the last geometry.
                                    With -volumes the positions are optimized at every volume, each time
                                    from the positions given. -continue goes on behind the geometries
                                    that had finished. Not with -afm, -fsm, -post or spin-orbit coupling
                                    -hubbard: Hubbard U (LDA+U) on the shells named, what init_orb_lapw
                                    prepares: ATOM is an element (every inequivalent atom of it) or the
                                    number of an inequivalent atom, L is d or f, U and J in eV (J may
                                    be left out: 0), such as 'Ni:d:8.0:0.95;2:f:6.0'; -dc: the double
                                    counting, fll (fully localized limit, default), amf (around the mean
                                    field) or hmf (mean field Hubbard). Writes CASE.inorb and CASE.indm
                                    (U and J in Ry) after the initialisation; the cycle runs as wienx scf
                                    -orb, bands and dos with the orbital potential. Forces (-fc) and
                                    -positions contain the term of the orbital potential, unless the
                                    shell has a local orbital in CASE.in1 (refused: not validated).
                                    With -phonons the shells are named by element and written for every
                                    displaced supercell (CASE_displacement_NNN.inorb, .indm). Needs
                                    -init -sp; not with -afm or -fsm. No value of U is assumed
                                    -phonons: phonons by finite displacements with Phonopy (not part of
                                    WienX, see wienx phonopy): a supercell of N1 x N2 x N3 cells of
                                    CASE.struct (the cell its positions refer to; for lattice R the
                                    three numbers must be equal), in which Phonopy
                                    names the displacements (-displacement: their length, default 0.01
                                    Angstrom); every displaced cell is initialised with the options of
                                    -init (its k-mesh thinned by the number of cells) and converged
                                    with those of -scf and forces (default -ec 0.00001 -fc 0.1); from
                                    the forces Phonopy makes dispersion along the usual path, density
                                    of states and thermal properties (-qmesh, default 16,16,16; -tmax,
                                    default 1000 K) and the modes at the zone centre with their
                                    representations. Writes CASE.phonons.json, FORCE_SETS,
                                    phonopy_disp.yaml, phonopy_params.yaml, CASE_unit.struct and
                                    CASE_displacement_NNN.struct/.scf; -continue skips displacements
                                    that had finished. Infrared and Raman activity are those allowed by
                                    symmetry; infrared intensities come with -born, Raman activities
                                    with -raman.
                                    -born: the Born effective charges of an insulator, from Berry
                                    phases (wienx berry) on K1 x K2 x K3 k-points of the cell of
                                    CASE.struct with every independent atom moved forth and back (more
                                    displaced cells, each converged with -cc, default 0.0001); they are
                                    written to CASE.phonons.json with the sum over the atoms, which
                                    should vanish, and give the infrared intensities of the modes at
                                    the zone centre (with -epsilon also the static dielectric tensor).
                                    -epsilon: the dielectric tensor of the electrons (Cartesian); nothing is
                                    assumed for it. With it Phonopy adds the dipole-dipole part, and the
                                    longitudinal modes are split from the transverse ones; without it
                                    the frequencies are those without that splitting. Either given as
                                    numbers, or the word calculated: then the unit cell as it is is
                                    converged once more and the tensor is made as wienx epsilon makes
                                    it, with -epsilon-k k-points (default 5000) and the states up to
                                    -epsilon-de Ry above the Fermi energy (default 4): independent
                                    particles, so usually larger than the measured one. Not for a
                                    metal, not with spin-orbit coupling
                                    -raman N: the Raman activities of the modes at the zone centre of an
                                    insulator, far from resonance. In the displaced cells of -born (they
                                    are calculated for either) the dielectric tensor of the electrons is
                                    made as wienx epsilon makes it, on N k-points of the whole zone with
                                    the states up to -raman-de Ry above the Fermi energy (default 4) and,
                                    with -raman-finer M (2 to 15), the transitions on a mesh M times
                                    finer by k.p; its change between forth and back gives the derivative
                                    of the polarizability of the cell by the position of every atom
                                    (angstrom^2), the eigenvectors the Raman tensor of every mode
                                    (angstrom^2/sqrt(amu)) and the activity 45 a^2 + 7 g^2 of a powder
                                    (angstrom^4/amu). Nothing is assumed for N: the derivative converges
                                    much more slowly than the tensor. Independent particles, no local
                                    fields; transverse eigenvectors, so the part of the electric field
                                    of a longitudinal mode is missing. Not for a metal, not with
                                    spin-orbit coupling
                                    -at-once N (1 to 16): N displaced cells at the same time, each in
                                    a directory displacement_NNN next to the case, which is removed when
                                    the cell has converged (its struct and scf file stay beside the case);
                                    the threads (OMP_NUM_THREADS, else the cores) are divided among them
                                    and the memory is that of N cycles. Forces and frequencies are those
                                    of the cells one after the other. The file .stop ends every running
                                    cell after its iteration; -continue begins the unfinished ones again.
                                    The displaced unit cells of -born and -raman run so too, each with
                                    its Berry phases and dielectric tensor; the cell without displacement
                                    of -epsilon calculated runs alone
                                    Not with -volumes, -positions, -afm, -fsm, -moments, -bands, -dos
                                    or -post; with -hubbard only for shells named by element
  wienx estimate CASE               how much memory the cycle will hold at most, from the files of the
                                    initialisation: the Fourier mesh of lapw0, the matrix size and the
                                    eigenvectors of lapw1 (an estimate; see validation/validate_memory.py).
                                    It holds for a process started with MALLOC_MMAP_THRESHOLD_=1048576 in
                                    its environment, as the application starts it; without, the allocator
                                    of glibc can keep up to half as much again
  wienx testconv CASE -p :ENE|:DIS -c LIMIT
                                    the convergence test of the cycle on CASE.scf: prints 1 or 0, the limit,
                                    the difference and the last value";

fn load(path: &str) -> Result<Structure> {
    let s: Structure = wienx_core::files::read_to_string(path)?.parse()?;
    s.validate()?;
    Ok(s)
}

/// The struct file as the application writes a structure: the whole conventional cell with lattice type
/// `P` (or `H`), every atom on its own, provisional sphere radii.
fn expand(path: &str, names: wienx_structure::wien2k::AtomNames) -> Result<String> {
    let invalid = |e: wienx_structure::Error| Error::Invalid(e.to_string());
    let import = wienx_structure::wien2k::read_struct(&wienx_core::files::read_to_string(path)?).map_err(invalid)?;
    Ok(wienx_structure::wien2k::write_struct(&import.structure, names)
        .map_err(invalid)?
        .text)
}

fn check(paths: &[&str]) -> bool {
    let mut ok = true;
    for path in paths {
        match load(path) {
            Ok(s) => println!(
                "{path}: ok, lattice {}, {} inequivalent atoms, {} atoms, {} operations{}",
                s.lattice,
                s.sites.len(),
                s.atom_count(),
                s.operations.len(),
                if s.has_inversion() { ", inversion" } else { "" }
            ),
            Err(e) => {
                eprintln!("{path}: {e}");
                ok = false;
            }
        }
    }
    ok
}

/// Run one command; `args` are the words after the program name. Messages go to the standard streams.
/// The exit code is 0 if the command did what it was asked, 1 if it ended with a result that is not a
/// success (a comparison that fails, a cycle that does not converge), 2 if it could not run.
pub fn run(args: &[String]) -> ExitCode {
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let done: Result<bool> = match args[..] {
        ["struct", "check", ref files @ ..] if !files.is_empty() => Ok(check(files)),
        ["struct", "format", file] => load(file).and_then(|s| s.to_struct_file()).map(|t| {
            print!("{t}");
            true
        }),
        ["struct", "expand", file] => expand(file, wienx_structure::wien2k::AtomNames::Numbered).map(|t| {
            print!("{t}");
            true
        }),
        ["struct", "expand", file, "-elements"] => expand(file, wienx_structure::wien2k::AtomNames::Element).map(|t| {
            print!("{t}");
            true
        }),
        ["nn", case, ref options @ ..] => programs::nn(case, options),
        ["setrmt", case, ref options @ ..] => programs::setrmt(case, options),
        ["sgroup", case, ref options @ ..] => programs::sgroup(case, options),
        ["symmetry", case, ref options @ ..] => programs::symmetry(case, options),
        ["kgen", case, ref options @ ..] => programs::kgen(case, options),
        ["lstart", case, ref options @ ..] => programs::lstart(case, options),
        ["lcore", case, ref options @ ..] => programs::lcore(case, options),
        ["dstart", case, ref options @ ..] => programs::dstart(case, options),
        ["coulomb", case, ref options @ ..] => programs::coulomb(case, options),
        ["lapw0", case, ref options @ ..] => programs::lapw0(case, options),
        ["lapw1", case, ref options @ ..] => programs::lapw1(case, options),
        ["kmesh", case, ref options @ ..] => init::kmesh_preview(case, options),
        ["spheres", case, ref options @ ..] => spheres::spheres(case, options),
        ["optimize", case, ref options @ ..] => volume::optimize(case, options),
        ["eosfit", case, ref options @ ..] => volume::eosfit(case, options),
        ["parabolfit", case, ref options @ ..] => volume::parabolfit(case, options),
        ["lapw2", case, ref options @ ..] => programs::lapw2(case, options),
        ["lapwso", case, ref options @ ..] => programs::lapwso(case, options),
        ["spaghetti", case, ref options @ ..] => programs::spaghetti(case, options),
        ["tetra", case, ref options @ ..] => programs::tetra(case, options),
        ["irrep", case, ref options @ ..] => programs::irrep(case, options),
        ["kpath", case, ref options @ ..] => bands::kpath(case, options),
        ["bands", case, ref options @ ..] => bands::bands(case, options),
        ["dos", case, ref options @ ..] => dos::dos(case, options),
        ["mixer", case, ref options @ ..] => programs::mixer(case, options),
        ["afminput", case, ref options @ ..] => programs::afminput(case, options),
        ["clmcopy", case, ref options @ ..] => programs::clmcopy(case, options),
        ["orb", case, ref options @ ..] => programs::orb(case, options),
        ["w2w", case, ref options @ ..] => programs::w2w(case, options),
        ["optic", case, ref options @ ..] => programs::optic(case, options),
        ["joint", case, ref options @ ..] => programs::joint(case, options),
        ["kram", case, ref options @ ..] => programs::kram(case, options),
        ["epsilon", case, ref options @ ..] => optics::epsilon(case, options),
        ["optics", case, ref options @ ..] => optics::optics(case, options),
        ["berry", case, ref options @ ..] => polarization::berry(case, options),
        ["struct_afm_check", case] => programs::struct_afm_check(case),
        ["instgen", case, ref options @ ..] => init::instgen(case, options),
        ["init", case, ref options @ ..] => init::init(case, options),
        ["scf", case, ref options @ ..] => programs::scf(case, options),
        ["testconv", case, ref options @ ..] => programs::testconv(case, options),
        ["calculate", case, ref options @ ..] => calculate::calculate(case, options),
        ["estimate", case, ref options @ ..] => estimate::estimate(case, options),
        ["spectra", case, ref options @ ..] => spectra::spectra(case, options),
        ["phonopy"] => {
            // one line of JSON, for the application
            match phonons::find() {
                Ok(found) => println!(
                    "{}",
                    serde_json::json!({ "available": true, "version": found.version, "python": found.python,
                        "versions": phonons::environment(&found) })
                ),
                Err(message) => println!("{}", serde_json::json!({ "available": false, "message": message })),
            }
            Ok(true)
        }
        _ => Err(Error::Invalid(format!("unknown command\n{USAGE}"))),
    };
    match done {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(2)
        }
    }
}
