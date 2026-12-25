//! What WienX can and cannot do yet. Shown in the application so that nothing is implied.

use serde::Serialize;

/// One capability with its status.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct Feature {
    /// Stable identifier.
    pub id: &'static str,
    /// Area of the product.
    pub area: &'static str,
    /// Name.
    pub name: &'static str,
    /// `planned`, `in_development`, `implemented`, `implemented_not_validated`, `experimental`,
    /// `validated`, `production` or `unsupported`.
    pub status: &'static str,
    /// Where it can be used: `gui`, `cli` or `none`.
    pub interface: &'static str,
    /// Conditions and limits.
    pub note: &'static str,
}

const fn f(
    id: &'static str,
    area: &'static str,
    name: &'static str,
    status: &'static str,
    interface: &'static str,
    note: &'static str,
) -> Feature {
    Feature {
        id,
        area,
        name,
        status,
        interface,
        note,
    }
}

const BITWISE: &str =
    "Output files identical to WIEN2k 24.1 (gfortran build) on the inputs listed in docs/RUST_MIGRATION_ROADMAP.md.";

/// The feature list. `docs/FEATURE_MATRIX.md` explains the statuses.
pub const FEATURES: [Feature; 40] = [
    f("app.projects", "Application", "Projects: create, rename, duplicate, archive, trash", "implemented", "gui", "SQLite index plus one folder per project."),
    f("app.hardware", "Application", "Hardware detection and live resource monitor", "implemented", "gui", "Linux /proc and /sys. GPUs are listed, not used."),
    f("app.verification", "Application", "Numerical verification run", "implemented", "gui", "Linear-algebra identities, Dirac energies of hydrogen-like ions, spherical-harmonics sum rule."),
    f("app.desktop", "Application", "Desktop window (Tauri)", "implemented", "gui", "Debian package for Ubuntu 24.04. Started and exercised on a virtual screen only; not yet tried on a physical display."),
    f("app.jobs", "Application", "Calculations as jobs: start, follow, cancel, inspect files", "implemented", "gui", "Job Manager: a self-consistent calculation is started from the structure of the project or from a WIEN2k struct file with a few settings (precision, k-points, functional, spin polarization, RKmax, convergence limits), runs in a process and directory of its own, and is followed iteration by iteration (energy, charge distance, Fermi energy, spin moment as the engine prints them), with the output and all files of the calculation. As many jobs at the same time as the settings say (one by default); the others wait, and the threads are shared out evenly between the jobs that may run. A running job can be cancelled at once or asked to stop after the iteration it is in. From the structure of a project the engine first finds the conventional cell and the equivalent atoms (sgroup) and sets the sphere radii (setrmt); that chain gives the files of the WIEN2k programs in 146 of 162 test structures, the others are refused by both or meet a known defect of the original. sgroup needs positions exact to 0.00001. For each job the processor time and the memory of its process are measured (on a GaAs calculation within 0.1 % and 1.1 % of /usr/bin/time). A memory check from these measured figures: a job waits until it fits beside the running ones (memory limit of the settings, memory of the machine); if the memory runs out the job started last is put back in the queue and continued later; a job over the limit alone is ended. After the initialisation the engine estimates what the cycle will hold (Fourier mesh, matrix size, eigenvectors; see STATUS.md for how close it came on measured calculations); the check uses it instead of waiting for the first iteration and puts a job back before the memory is taken. Not available: pause, priorities, an estimate before the initialisation (a job that never ran starts on a guess)."),
    f("app.checkpoints", "Application", "Continuing calculations that ended before their time", "implemented", "gui", "A calculation that was cancelled, interrupted by the end of the application, stopped by an error, or that used its iterations without converging is continued from its page. As run_lapw started again: an initialisation that had finished is kept, the cycle starts from the density of the last finished iteration with a new history of the mixer. Checked on Si and GaAs: stopped after 3 iterations and started again, WienX and WIEN2k take the same number of iterations with the same energies (within 1e-8 Ry); with the process killed at nine different moments the continued calculation converges to the energy of the uninterrupted one. After a kill or cancel the mixer starts anew, which can cost iterations. A calculation that was asked to stop after its iteration, or that ran out of iterations, keeps the history of the mixer (as run_lapw -NI): on Si and GaAs it then takes the iterations and gives the energy of the calculation that was never stopped, and matches WIEN2k stopped and started the same way (same iterations, energies within 1e-8 Ry). There are no checkpoints other than the files of the calculation, and no pause within an iteration."),
    f("app.hdf5", "Application", "HDF5 storage of large arrays", "planned", "none", "No large arrays are produced yet."),
    f("structure.model", "Structure", "Structure editing and validation", "implemented", "gui", "General P1 cell; lattice, sites, supercell, wrap; errors and warnings with explanations."),
    f("structure.cif", "Structure", "CIF import and export", "implemented", "gui", "Import needs the symmetry operations listed in the file; a space-group name alone is refused. Partial occupancy is ignored with a note."),
    f("structure.struct", "Structure", "WIEN2k struct import", "implemented", "gui", "Centring translations are applied. Sphere radii and radial meshes are not carried over."),
    f("structure.symmetry", "Structure", "Symmetry operations from the structure", "implemented", "gui", "Direct search; group orders checked for diamond, zinc blende, hcp, fcc, quartz. No space-group name. Up to 600 sites."),
    f("structure.spacegroup-tables", "Structure", "Space-group tables and names", "planned", "none", ""),
    f("engine.nn", "Engine", "Neighbour distances and sphere overlap (nn)", "validated", "cli", BITWISE),
    f("engine.symmetry", "Engine", "Space-group and site symmetry for struct files (symmetry)", "validated", "cli", BITWISE),
    f("engine.kgen", "Engine", "k-mesh generation (kgen)", "validated", "cli", BITWISE),
    f("engine.lstart", "Engine", "Free-atom densities and input templates (lstart)", "validated", "cli", "Output files identical to WIEN2k 24.1 for H to Lr with LDA, PBE, WC, PBEsol; kinetic-energy densities after correcting one index error of the original."),
    f("engine.lcore", "Engine", "Core states in the crystal potential (lcore)", "validated", "cli", "Output files identical to WIEN2k 24.1 on 517 runs. Core stress tensor not implemented."),
    f("engine.dstart", "Engine", "Starting density from atomic densities (dstart)", "validated", "cli", "Density files identical to WIEN2k 24.1 on 110 cases (312 runs) (reference built with tau_mode initialised and scalar math). Smoothing modes 1-3, -half and -tau not implemented."),
    f("engine.coulomb", "Engine", "Coulomb potential from the density (first stage of lapw0)", "validated", "cli", "Every intermediate and final number identical to WIEN2k 24.1 on 114 cases, and case.vcoul byte-identical (reference on one thread with sequential radial sums). EECE and HYBR not implemented; spheres with only the L=0 harmonic are refused (the original fails there)."),
    f("engine.lapw0", "Engine", "Potential from the density (lapw0)", "validated", "cli", "wienx lapw0 with LDA, PBE or PBEsol: Coulomb and exchange-correlation potential, electric field gradients, force term, energy integral; with the spin densities clmup and clmdn the potentials of both spins (vspup, vspdn, vnsup, vnsdn), validated on 24 spin-polarized starting densities. Against WIEN2k 24.1: files vcoul and vsp byte-identical, vns/r2v/vtotal/scf0 and the energies equal to rounding (Fourier transforms). Not available: other functionals, EECE/HYBR, electric and magnetic fields, stress, output0. In place of the original inside its SCF cycle: silicon identical in every iteration, GaAs within 2e-8 Ry."),
    f("engine.lapw1", "Engine", "LAPW/APW+lo Hamiltonian, overlap and eigenvalues (lapw1)", "validated", "cli", "wienx lapw1, real and complex version, with -up or -dn for one spin of a spin-polarized calculation: linearization energies, LAPW, APW+lo and local orbitals, plane-wave lists, overlap and Hamiltonian, eigenvalues and eigenvectors in the energy window; writes energy, vector, scf1 and nsh. Against WIEN2k 24.1: overlap matrices identical bit for bit and Hamiltonians to rounding in 186 cases, 144,016 eigenvalues of 105 complete runs within 1e-11 Ry, and silicon and GaAs reproduce the SCF cycle of the original with this command in place of lapw1. Not available: band-structure k-lists, iterative diagonalization, orbital potentials, meta-GGA, MPI. Slower than the original for large matrices (about six times at 900 basis functions)."),
    f("engine.lapw2", "Engine", "Valence density and Fermi energy (lapw2)", "validated", "cli", "wienx lapw2, real and complex version: Fermi energy and weights by the tetrahedron method or with a Fermi function (TEMP, TEMPS), valence density in the spheres and between them, partial charges; with -up or -dn for one spin of a spin-polarized calculation, the Fermi energy from the eigenvalues of both spins (20 spin-polarized cases: scf2 and weight of both spins byte-identical to WIEN2k 24.1). Against WIEN2k 24.1 on 100 cases: files scf2 and weight byte-identical, clmval within 5e-14 of its largest coefficient; runs in place of the original inside the SCF cycle (Si, GaAs). Not implemented: GAUSS, ROOT and ALL, forces, modes QTL and EFG, output2. The mixer and the cycle do not take spin polarization yet."),
    f("engine.mixer", "Engine", "Density mixing", "experimental", "cli", "wienx mixer, also for spin-polarized calculations (densities of both spins, charges of each spin, magnetic moments, hyperfine fields): total density, normalization, charge distance, total energy; straight mixing (PRATT) and the multisecant scheme MSR1 with the default settings. Against WIEN2k 24.1: PRATT and the first MSR1 step byte-identical on 100 cases; 62 recorded MSR1 steps of Si, GaAs, MoS2 and Te agree within 1.1e-10 in the density. With the file .lcore the superposed core densities of case.clmsc take the place of case.clmcor (byte-identical on 100 cases). With spin polarization: PRATT, the first MSR1 step and the superposed core byte-identical on 10 magnetic cases, and the 17 mixer calls of a recorded runsp_lapw run of bcc Fe within 8.2e-12 in the density. Other schemes and options of MSR1 (spin flips among them) and density matrices are not implemented."),
    f("engine.init", "Engine", "Initialisation of a calculation (init_lapw)", "experimental", "cli", "wienx init prepares a calculation from the struct file alone, as init_lapw of WIEN2k 24.1 does in batch mode: neighbours, symmetry, atomic configurations, atomic densities, the inputs of the cycle with the choices of the precision setting, k-mesh and starting density. With -sp also the starting densities of both spins. Against init_lapw -b on 162 structures with eleven sets of options (28 of the structures with -sp): all files byte-identical in 139; the rest stop in both or differ by recorded defects of the original symmetry program. wienx instgen writes the atomic configurations with the moment of each atom up, down or absent (instgen_lapw with -up, -dn, -nm, -ask: 790 files byte-identical), and init -moments takes them for an antiferromagnetic start. At the precisions 2 and 3 (spheres set back to 2.35 bohr, core limit lowered against leaking core charge, HDLOs): 139 of 162 identical as well, silicon and Fe4N to convergence within 4e-8 Ry of run_lapw. Not available: reduction of the sphere radii, sgroup, the interactive mode."),
    f("engine.setrmt", "Engine", "Sphere radii from neighbour distances (setrmt_lapw)", "validated", "gui", "wienx setrmt, and the choice Sphere radii of a new calculation: every bond is shared out between its two atoms by the RKmax their elements need, all atoms of an element get the same radius. Against setrmt_lapw of WIEN2k 24.1: the struct file with the new radii byte-identical in 647 of 647 calls (all options)."),
    f("engine.sgroup", "Engine", "Space group and conventional cell (sgroup)", "validated", "gui", "wienx sgroup, and the choice Symmetry of a new calculation: finds the true translations, the Bravais lattice, the space group with its standard axes and origin and the sets of equivalent atoms of a struct file, and writes the report and the struct file in that setting. Both files are byte for byte those of sgroup of WIEN2k 24.1 in 5103 of 5435 test files; 331 are refused by both with the same message, and one that the original writes as P1 with two operations is refused on purpose. All 230 space groups are covered."),
    f("engine.exact_positions", "Engine", "Rounded positions made exact for the symmetry found", "experimental", "gui", "wienx sgroup -tol T -exact, and the choices for rounded positions of a new calculation. Not a step of WIEN2k: for structures that carry 1/3 as 0.3333 the symmetry is found with a tolerance, every atom is moved onto its site and the cell gets the shape of its lattice; sgroup then runs as usual. Checked on 4452 structures spoiled from a known exact form: 4222 recovered with the group of the exact structure, 77 as a subgroup, 153 refused, none wrong; every result is found unchanged by sgroup of WIEN2k 24.1. The tolerance is the user's statement about the accuracy of the positions."),
    f("engine.scf", "Engine", "Self-consistent field cycle and total energy", "experimental", "cli", "wienx scf runs the cycle (lapw0, lapw1, lapw2, lcore, mixer, convergence tests), without spin polarization as run_lapw and with it as runsp_lapw (lapw1, lapw2 and lcore for each spin), with straight mixing (PRATT) or the default multisecant mixer MSR1 of WIEN2k. Silicon and GaAs: same number of iterations as WIEN2k 24.1 and final energies within 1e-8 Ry, also when both start from the struct file alone (wienx init against init_lapw). Spin-polarized: bcc Fe in the 17 iterations of runsp_lapw, final energy and moment (2.2145 Bohr magnetons) as printed. Started from the application through the Job Manager. Not implemented: spin-orbit coupling, fixed spin moment, forces, k-points in parallel."),
    f("engine.forces", "Engine", "Forces and structure optimisation", "planned", "none", ""),
    f("engine.spin", "Engine", "Spin-polarised calculations", "experimental", "gui", "The choices Magnetism and Starting moments of a new calculation; wienx init -sp [-moments LETTERS] and wienx scf run a collinear spin-polarized calculation as init_lapw -sp and runsp_lapw do; every program of the cycle is compared with the original for both spins. Whole calculations are compared on few materials so far (see engine.scf). bcc Fe started from the application gives the iterations, energy and moment of WIEN2k. Antiferromagnetic starts (atoms that are to differ must be different atoms of the structure): bcc Fe and Cr with opposite moments reach the energy of runsp_lapw within 3e-8 Ry and its moments within 1e-4, on a different path after the first 9 to 12 iterations and in one or two iterations more. The symmetry between the two spins is not enforced (no runafm_lapw). Not available: fixed spin moment, spin-orbit coupling, orbital potentials."),
    f("engine.so", "Engine", "Spin-orbit coupling (lapwso)", "planned", "none", ""),
    f("engine.bands", "Engine", "Band structure", "planned", "none", ""),
    f("engine.dos", "Engine", "Density of states", "planned", "none", ""),
    f("engine.optic", "Engine", "Optical properties", "planned", "none", ""),
    f("engine.efg", "Engine", "Electric field gradients", "planned", "none", ""),
    f("numerics.reference", "Numerics", "Reference linear-algebra backend (pure Rust)", "implemented", "gui", "Jacobi eigensolver, Cholesky, LU. Correct but O(n³) with a large constant; for verification, not production."),
    f("numerics.faer", "Numerics", "Linear-algebra backend faer (pure Rust)", "implemented", "none", "Passes the 10 backend checks; as fast as the system OpenBLAS on the development machine. Chosen for lapw1 (DECISIONS D-014); not used by an engine program yet."),
    f("numerics.lapack", "Numerics", "LAPACK / OpenBLAS backend", "implemented", "none", "Passes the 10 backend checks. Needs OpenBLAS on the system; kept as a cross-check, not linked into the applications."),
    f("numerics.fft", "Numerics", "Three-dimensional FFT (rustfft, pure Rust)", "implemented", "none", "Agrees with the defining sums to 1e-13 on mixed-radix and prime meshes. Not used by an engine program yet."),
    f("runtime.mpi", "Runtime", "MPI, Slurm and GPU execution", "planned", "none", "After the single-node engine is validated."),
];
