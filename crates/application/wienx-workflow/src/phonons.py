"""What WienX asks of Phonopy, in three tasks. WienX writes this file into the directory of a calculation and
runs it with the Python that has Phonopy: `python phonons.py REQUEST.json ANSWER.json`.

Lengths are in angstrom, forces in eV/angstrom, frequencies in THz: the units of Phonopy. Nothing here knows
about WIEN2k files; the cells come from WienX and the forces from its engine.

task "displacements": the supercell and the displaced supercells of the finite-displacement method for the
    unit cell given, with the atoms of every displaced cell that its symmetry makes equivalent. Writes
    phonopy_disp.yaml, which the second task reads.
task "born": the displaced unit cells for the Born effective charges, see born_displacements.
task "results": force constants from the forces on all atoms of every displaced supercell; dispersion along
    the path given, density of states, thermal properties, and the modes at the zone centre with their
    irreducible representations. Writes FORCE_SETS and phonopy_params.yaml for further work with Phonopy.
"""

import json
import sys
import traceback
import warnings
from collections.abc import Mapping

import numpy as np


def field(data, name, what="the symmetry dataset"):
    """One entry of a symmetry dataset of spglib or Phonopy, whichever way this version gives it: spglib up to
    2.4 returns a dictionary (data["equivalent_atoms"]), from 2.5 an object with attributes
    (data.equivalent_atoms) whose dictionary access is deprecated; Phonopy passes on what spglib gave it. The
    kind is looked at, not the version."""
    if data is None:
        raise RuntimeError(f"{what} was not found: no symmetry within the tolerance")
    if isinstance(data, Mapping):
        if name in data:
            return data[name]
        raise RuntimeError(f"{what} has no entry '{name}' (it has: {', '.join(sorted(str(k) for k in data))})")
    if hasattr(data, name):
        return getattr(data, name)
    try:  # an object that is read like a dictionary only
        return data[name]
    except Exception:
        entries = sorted(k for k in dir(data) if not k.startswith("_"))
        raise RuntimeError(f"{what} ({type(data).__name__}) has no entry '{name}' (it has: {', '.join(entries)})") from None


def first(thing, *names):
    """The first of the names that this version of Phonopy has on an object, called if it is a method."""
    for name in names:
        if hasattr(thing, name):
            value = getattr(thing, name)
            return value() if callable(value) else value
    raise RuntimeError(f"this version of Phonopy has none of {', '.join(names)} on its {type(thing).__name__}")


def dataset_of(symmetry):
    """The symmetry dataset that Phonopy keeps for a cell: a property in the versions of today, a method before."""
    data = symmetry.dataset if hasattr(symmetry, "dataset") else symmetry.get_dataset()
    if data is None:
        raise RuntimeError("Phonopy found no symmetry dataset for the cell")
    return data


def symmetry_of(displaced, tolerance, what):
    """The atoms that the symmetry of a displaced cell makes equivalent, its space group and the number of its
    operations, from spglib."""
    import spglib

    data = spglib.get_symmetry_dataset((displaced.cell, displaced.scaled_positions, displaced.numbers), symprec=tolerance)
    if data is None:
        raise RuntimeError(f"the symmetry of {what} was not found")
    equivalent = [int(i) for i in field(data, "equivalent_atoms")]
    if len(equivalent) != len(displaced.numbers):
        raise RuntimeError(f"the symmetry of {what} names {len(equivalent)} atoms, the cell has {len(displaced.numbers)}")
    return {"equivalent": equivalent, "space_group": str(field(data, "international")), "operations": len(field(data, "rotations"))}


def versions():
    """What runs here, for the record of a calculation and for the message when something fails."""
    from importlib import metadata

    found = {"python": sys.version.split()[0], "executable": sys.executable}
    for package in ("phonopy", "spglib", "numpy", "scipy", "h5py", "PyYAML"):
        try:
            found[package.lower()] = metadata.version(package)
        except Exception:
            found[package.lower()] = None
    return found


def cell_of(request):
    from phonopy.structure.atoms import PhonopyAtoms

    return PhonopyAtoms(numbers=request["numbers"], cell=np.array(request["lattice"], dtype=float),
                        scaled_positions=np.array(request["positions"], dtype=float))


def displacements(request):
    import phonopy
    from phonopy import Phonopy

    tolerance = request.get("symmetry_tolerance", 1e-5)
    phonon = Phonopy(cell_of(request), supercell_matrix=np.diag(request["supercell"]),
                     primitive_matrix=np.array(request["primitive"], dtype=float), symprec=tolerance)
    phonon.generate_displacements(distance=request["distance"])
    phonon.save("phonopy_disp.yaml")
    supercell = phonon.supercell
    cells = []
    for row, displaced in zip(phonon.displacements, phonon.supercells_with_displacements):
        cells.append({
            "atom": int(row[0]),
            "vector": [float(x) for x in row[1:4]],
            "positions": displaced.scaled_positions.tolist(),
            **symmetry_of(displaced, tolerance, f"displaced supercell {len(cells) + 1}"),
        })
    return {
        "phonopy": phonopy.__version__,
        "space_group": str(field(dataset_of(phonon.symmetry), "international")),
        "primitive_atoms": len(phonon.primitive),
        "supercell": {
            "lattice": np.array(supercell.cell).tolist(),
            "positions": supercell.scaled_positions.tolist(),
            "numbers": [int(z) for z in supercell.numbers],
            # for every atom of the supercell: the atom of the unit cell given that it is an image of
            "unit_atom": [int(supercell.u2u_map[i]) for i in supercell.s2u_map],
        },
        "displacements": cells,
    }


def born_displacements(request):
    """The displaced unit cells from which the Born effective charges are made: every atom that the symmetry
    leaves independent, moved forth and back along the directions that Phonopy chooses for it. With them, what
    turns the changes of the polarization into the tensors of all atoms: for a displaced atom the rotations
    (Cartesian) of the operations that leave its site in place, and for every atom of the unit cell the
    independent atom it is an image of with the rotation that takes one to the other. Writes no file."""
    import phonopy
    from phonopy import Phonopy

    tolerance = request.get("symmetry_tolerance", 1e-5)
    phonon = Phonopy(cell_of(request), supercell_matrix=np.eye(3, dtype=int),
                     primitive_matrix=np.array(request["primitive"], dtype=float), symprec=tolerance)
    phonon.generate_displacements(distance=request["distance"], is_plusminus=True)
    cell = phonon.supercell
    if [int(i) for i in cell.s2u_map] != list(range(len(cell))):
        raise RuntimeError("Phonopy changed the order of the atoms of the unit cell")
    lattice = np.array(cell.cell, dtype=float)
    # rows of the lattice are its vectors: a rotation r of fractional coordinates is L^T r L^-T for Cartesian ones
    cartesian = lambda r: lattice.T @ np.array(r, dtype=float) @ np.linalg.inv(lattice.T)
    symmetry = phonon.symmetry
    operations = first(symmetry, "symmetry_operations", "get_symmetry_operations")
    rotations = field(operations, "rotations", "the symmetry operations of Phonopy")
    translations = field(operations, "translations", "the symmetry operations of Phonopy")
    positions = cell.scaled_positions
    independent = [int(i) for i in symmetry.get_map_atoms()]
    images = []
    for atom, source in enumerate(independent):
        for r, t in zip(rotations, translations):
            apart = r @ positions[source] + t - positions[atom]
            if np.abs(apart - np.rint(apart)).max() < 10 * tolerance:
                images.append({"of": source, "rotation": cartesian(r).tolist()})
                break
        else:
            raise RuntimeError("no operation takes an independent atom to its image")
    cells = []
    for row, displaced in zip(phonon.displacements, phonon.supercells_with_displacements):
        atom = int(row[0])
        cells.append({
            "atom": atom,
            "vector": [float(x) for x in row[1:4]],
            "positions": displaced.scaled_positions.tolist(),
            **symmetry_of(displaced, tolerance, f"displaced unit cell {len(cells) + 1}"),
            "site_rotations": [cartesian(r).tolist() for r in symmetry.get_site_symmetry(atom)],
        })
    return {"phonopy": phonopy.__version__, "space_group": str(field(dataset_of(symmetry), "international")), "lattice": lattice.tolist(),
            "images": images, "displacements": cells}


def activity(irreps):
    """Which sets of degenerate modes the selection rules allow in infrared absorption and in Raman scattering:
    whether their representation is contained in that of a vector, and in that of a symmetric tensor."""
    rotations = np.array(first(irreps, "conventional_rotations", "_conventional_rotations"), dtype=float)
    vector = np.array([np.trace(r) for r in rotations])
    tensor = np.array([(np.trace(r) ** 2 + np.trace(r @ r)) / 2 for r in rotations])
    out = []
    for characters in np.array(first(irreps, "characters", "get_characters", "_characters")):
        contained = lambda other: abs(np.sum(np.conj(characters) * other)) / len(rotations) > 0.5
        out.append((bool(contained(vector)), bool(contained(tensor))))
    return out


# modes below this (THz) do not enter the thermal properties
THERMAL_CUTOFF = 0.01

# modes at the zone centre closer than this (THz) are taken as one degenerate set
DEGENERATE_WITHIN = 1e-4


def infrared(phonon, charges, nac_factor, dielectric):
    """The infrared intensities of the modes at the zone centre, from the Born effective charges (of the atoms of
    the primitive cell, e) and the eigenvectors of the dynamical matrix without the field of the longitudinal
    modes, which is what light, being transverse, drives. The dipole a mode makes per unit of its normal
    coordinate is Z_a = sum_kb Z*_k,ab e(kb)/sqrt(M_k) in e/sqrt(amu), and the absorption integrated over the
    line is proportional to |Z|^2. Phonopy must have run the zone centre with eigenvectors before.

    With the dielectric tensor of the electrons, also what the modes add to it at low frequency:
    4 pi/volume sum_m Z_m Z_m^T / omega_m^2, the static dielectric tensor being the sum of both."""
    frequencies = np.array(phonon.qpoints.frequencies[0], dtype=float)
    vectors = np.array(phonon.qpoints.eigenvectors[0])
    masses = np.array(phonon.primitive.masses, dtype=float)
    atoms = len(masses)
    if charges.shape != (atoms, 3, 3) or vectors.shape != (3 * atoms, 3 * atoms):
        raise RuntimeError("the Born charges do not belong to the eigenvectors of the primitive cell")
    # Z*[k, a, b] is the polarization along a for a displacement along b
    weighted = (charges / np.sqrt(masses)[:, None, None]).transpose(1, 0, 2).reshape(3, 3 * atoms)
    dipoles = (weighted @ vectors).T  # one vector per mode
    # the three translations: no frequency, and no dipole once the sum rule holds
    acoustic = set(int(i) for i in np.argsort(np.abs(frequencies))[:3])
    modes = []
    for m, z in enumerate(dipoles):
        strength = np.real(np.outer(z, np.conj(z)))
        modes.append({"frequency": float(frequencies[m]), "acoustic": m in acoustic,
                      "intensity": float(np.trace(strength)), "strength": strength.tolist()})
    # modes of one frequency share a line: only the sum over them does not depend on how the eigenvectors of
    # a degenerate set were chosen
    lines = []
    for m in np.argsort(frequencies):
        m = int(m)
        if lines and not modes[m]["acoustic"] and not lines[-1]["acoustic"] and abs(frequencies[m] - frequencies[lines[-1]["modes"][-1]]) < DEGENERATE_WITHIN:
            lines[-1]["modes"].append(m)
        elif lines and modes[m]["acoustic"] and lines[-1]["acoustic"]:
            lines[-1]["modes"].append(m)
        else:
            lines.append({"modes": [m], "acoustic": modes[m]["acoustic"]})
    for line in lines:
        strength = sum(np.array(modes[m]["strength"]) for m in line["modes"])
        line["frequency"] = float(np.mean(frequencies[line["modes"]]))
        line["intensity"] = float(np.trace(strength))
        line["strength"] = strength.tolist()
    out = {"units": "e^2/amu", "modes": modes, "lines": lines}
    if dielectric is not None:
        unstable = [m for m in range(len(modes)) if m not in acoustic and frequencies[m] <= 0.0]
        if unstable:
            out["no_static_dielectric"] = "a mode at the zone centre is unstable"
        else:
            # Phonopy: frequency = sqrt(eigenvalue in eV/(angstrom^2 amu)) times this factor
            to_thz = float(phonon.unit_conversion_factor) if hasattr(phonon, "unit_conversion_factor") else float(phonon._factor)
            lattice = np.zeros((3, 3))
            for m, mode in enumerate(modes):
                if m not in acoustic:
                    lattice += np.array(mode["strength"]) / (frequencies[m] / to_thz) ** 2
            lattice *= 4.0 * np.pi * nac_factor / float(phonon.primitive.volume)
            out["dielectric_of_the_lattice"] = lattice.tolist()
            out["static_dielectric"] = (np.array(dielectric, dtype=float) + lattice).tolist()
    return out


def raman(phonon, derivatives):
    """The Raman tensors of the modes at the zone centre from the derivatives of the polarizability of the cell
    with respect to the positions of the atoms of the primitive cell (angstrom^2; [k, a, b, c]: component ab for
    atom k moved along c): `dα_ab/dQ_m = Σ_kc (dα_ab/du_kc) e_m(kc)/sqrt(M_k)` in angstrom^2/sqrt(amu), and the
    activity of a powder `45 a² + 7 γ²` with the mean `a` and the anisotropy `γ` of that tensor."""
    frequencies = np.array(phonon.qpoints.frequencies[0], dtype=float)
    vectors = np.array(phonon.qpoints.eigenvectors[0])
    masses = np.array(phonon.primitive.masses, dtype=float)
    atoms = len(masses)
    if derivatives.shape != (atoms, 3, 3, 3) or vectors.shape != (3 * atoms, 3 * atoms):
        raise RuntimeError("the derivatives of the polarizability do not belong to the eigenvectors of the primitive cell")
    weighted = (derivatives / np.sqrt(masses)[:, None, None, None]).transpose(1, 2, 0, 3).reshape(3, 3, 3 * atoms)
    acoustic = set(int(i) for i in np.argsort(np.abs(frequencies))[:3])

    def invariants(t):
        mean = (t[0, 0] + t[1, 1] + t[2, 2]) / 3.0
        anisotropy = (0.5 * (abs(t[0, 0] - t[1, 1]) ** 2 + abs(t[1, 1] - t[2, 2]) ** 2 + abs(t[2, 2] - t[0, 0]) ** 2)
                      + 3.0 * (abs(t[0, 1]) ** 2 + abs(t[0, 2]) ** 2 + abs(t[1, 2]) ** 2))
        return float(abs(mean) ** 2), float(anisotropy)

    modes = []
    for m in range(3 * atoms):
        vector = vectors[:, m]
        # at the zone centre an eigenvector is real up to a phase: the phase of its largest component is taken off
        largest = vector[np.argmax(np.abs(vector))]
        vector = vector * (np.conj(largest) / abs(largest))
        tensor = weighted @ vector
        tensor = 0.5 * (tensor + tensor.T)
        mean2, anisotropy2 = invariants(tensor)
        modes.append({"frequency": float(frequencies[m]), "acoustic": m in acoustic,
                      "tensor": np.real(tensor).tolist(), "largest_imaginary_part": float(np.abs(np.imag(tensor)).max()),
                      "mean_squared": mean2, "anisotropy_squared": anisotropy2,
                      "activity": 45.0 * mean2 + 7.0 * anisotropy2})
    lines = []
    for m in np.argsort(frequencies):
        m = int(m)
        if lines and not modes[m]["acoustic"] and not lines[-1]["acoustic"] and abs(frequencies[m] - frequencies[lines[-1]["modes"][-1]]) < DEGENERATE_WITHIN:
            lines[-1]["modes"].append(m)
        elif lines and modes[m]["acoustic"] and lines[-1]["acoustic"]:
            lines[-1]["modes"].append(m)
        else:
            lines.append({"modes": [m], "acoustic": modes[m]["acoustic"]})
    for line in lines:
        mean2 = sum(modes[m]["mean_squared"] for m in line["modes"])
        anisotropy2 = sum(modes[m]["anisotropy_squared"] for m in line["modes"])
        line["frequency"] = float(np.mean(frequencies[line["modes"]]))
        line["mean_squared"], line["anisotropy_squared"] = mean2, anisotropy2
        line["activity"] = 45.0 * mean2 + 7.0 * anisotropy2
        # scattered light polarized across over along the polarization of the incoming light, for a powder
        line["depolarization"] = None if 45.0 * mean2 + 4.0 * anisotropy2 <= 0.0 else 3.0 * anisotropy2 / (45.0 * mean2 + 4.0 * anisotropy2)
        # what does not depend on the choice among degenerate eigenvectors: the sum of the squares of each element
        line["squares"] = sum(np.array(modes[m]["tensor"]) ** 2 for m in line["modes"]).tolist()
    # a ratio of two numbers that are zero but for rounding says nothing
    largest = max((line["activity"] for line in lines), default=0.0)
    for line in lines:
        if line["acoustic"] or line["activity"] <= 1e-12 * largest:
            line["depolarization"] = None
    return {"units": "angstrom^4/amu", "tensor_units": "angstrom^2/sqrt(amu)", "modes": modes, "lines": lines}


# e^2/(4 pi epsilon_0) in eV angstrom (CODATA 2018)
E2_EV_ANGSTROM = 14.399645478425668


def nac_factor_of_phonopy():
    """The factor that Phonopy has for charges in e, lengths in angstrom and force constants in eV/angstrom^2 (its
    units for VASP): the function has had two names, and what it returns has been a dictionary and an object. It
    must be e^2/(4 pi epsilon_0); if this version gives something else, or nothing, that constant is taken."""
    import phonopy.interface.calculator as calculator

    for name in ("get_calculator_physical_units", "get_default_physical_units"):
        if hasattr(calculator, name):
            try:
                value = float(field(getattr(calculator, name)("vasp"), "nac_factor", "the units of Phonopy"))
            except Exception:
                continue
            if abs(value - E2_EV_ANGSTROM) < 1e-4 * E2_EV_ANGSTROM:
                return value
    return E2_EV_ANGSTROM


def dipole_dipole(phonon):
    """How this version of Phonopy takes the dipole-dipole part of the force constants off and adds it back
    between the points of the supercell (Gonze and Lee): versions that still have the switch leave the sum in
    real space out unless asked ("reciprocal_only"), the versions of today always add it ("full"). At the zone
    centre both are the same; away from it, and the more so the smaller the supercell, they are not."""
    try:
        matrix = phonon.dynamical_matrix
    except Exception:
        return "unknown"
    if type(matrix).__name__ != "DynamicalMatrixGL":
        return "unknown"
    if hasattr(matrix, "_with_full_terms"):
        return "full" if matrix._with_full_terms else "reciprocal_only"
    return "full"


def load_displacements(tolerance):
    """The cells and displacements that the first task wrote into phonopy_disp.yaml, and nothing else. Phonopy,
    when it loads such a file, also takes in what it finds beside it under its usual names (FORCE_SETS, BORN,
    FORCE_CONSTANTS, force_constants.hdf5): files of an earlier calculation in this directory, of another
    supercell perhaps, would end the task or, worse, enter the result. So the file is loaded from an empty
    directory; forces, charges and dielectric tensor are given here and nowhere else."""
    import os
    import tempfile

    import phonopy

    here = os.getcwd()
    source = os.path.join(here, "phonopy_disp.yaml")
    if not os.path.isfile(source):
        raise RuntimeError("phonopy_disp.yaml is not here: the displacements have to be made before the results")
    with tempfile.TemporaryDirectory(dir=here, prefix="phonopy_load_") as empty:
        os.chdir(empty)
        try:
            return phonopy.load(source, produce_fc=False, is_nac=False, symprec=tolerance)
        finally:
            os.chdir(here)


def results(request):
    import phonopy
    from phonopy.file_IO import write_FORCE_SETS

    phonon = load_displacements(request.get("symmetry_tolerance", 1e-5))
    forces = [np.array(f, dtype=float) for f in request["forces"]]
    atoms = len(phonon.supercell)
    if len(forces) != len(phonon.displacements) or any(f.shape != (atoms, 3) for f in forces):
        raise RuntimeError(f"the forces do not belong to the displacements of phonopy_disp.yaml: {len(forces)} sets of forces "
                           f"for {len(phonon.displacements)} displaced supercells of {atoms} atoms")
    if any(not np.isfinite(f).all() for f in forces):
        raise RuntimeError("a force is not a number: force constants are not made from an incomplete set of forces")
    # the sum of the forces on a cell is not zero to rounding in a calculation: it is taken off, and told
    drift = [float(np.linalg.norm(f.mean(axis=0))) for f in forces]
    phonon.forces = [f - f.mean(axis=0) for f in forces]
    phonon.produce_force_constants()
    write_FORCE_SETS(phonon.dataset, "FORCE_SETS")
    phonon.save("phonopy_params.yaml", settings={"force_sets": True, "force_constants": True})
    answer = {"phonopy": phonopy.__version__, "drift": drift, "primitive_atoms": len(phonon.primitive),
              "primitive_volume": float(phonon.primitive.volume)}

    # Born effective charges and the dielectric tensor of the electrons: the dipole-dipole part of the
    # dynamical matrix, which splits the longitudinal from the transverse modes near the zone centre
    born = request.get("born")
    if born is not None:
        charges = np.array(born["charges"], dtype=float)
        supercell = phonon.supercell
        unit_atom = [int(supercell.u2u_map[i]) for i in supercell.s2u_map]
        if charges.shape != (max(unit_atom) + 1, 3, 3):
            raise RuntimeError("the Born charges do not belong to the atoms of the unit cell")
        # the acoustic sum rule: the mean over the atoms is taken off, and told
        mean = charges.mean(axis=0)
        charges = charges - mean
        primitive = np.array([charges[unit_atom[s]] for s in phonon.primitive.p2s_map])
        # e^2/(4 pi epsilon_0) in eV angstrom: charges in e, lengths in angstrom, force constants in eV/angstrom^2
        factor = nac_factor_of_phonopy()
        born_primitive, nac_factor = primitive, float(factor)
        if born.get("dielectric") is not None:
            phonon.nac_params = {"born": primitive, "dielectric": np.array(born["dielectric"], dtype=float), "factor": float(factor)}
            phonon.save("phonopy_params.yaml", settings={"force_sets": True, "force_constants": True})
            answer["lo_to"] = {"sum_rule_removed": mean.tolist(), "dipole_dipole": dipole_dipole(phonon)}

    # the derivatives of the polarizability by the positions of the atoms: Raman tensors at the zone centre
    derivatives = request.get("raman")
    if derivatives is not None:
        of_unit = np.array(derivatives["derivatives"], dtype=float)
        supercell = phonon.supercell
        unit_atom = [int(supercell.u2u_map[i]) for i in supercell.s2u_map]
        if of_unit.shape != (max(unit_atom) + 1, 3, 3, 3):
            raise RuntimeError("the derivatives of the polarizability do not belong to the atoms of the unit cell")
        # a translation of the crystal changes nothing: the mean over the atoms is taken off, and told
        raman_mean = of_unit.mean(axis=0)
        of_unit = of_unit - raman_mean
        raman_primitive = np.array([of_unit[unit_atom[s]] for s in phonon.primitive.p2s_map])

    # the dispersion: every segment with its own points
    paths = [np.linspace(np.array(s["from"], dtype=float), np.array(s["to"], dtype=float), int(s["points"])) for s in request["path"]]
    if paths:
        phonon.run_band_structure(paths, with_eigenvectors=False)
        bands = phonon.band_structure
        answer["bands"] = [{"from": s["from_label"], "to": s["to_label"], "distances": np.array(d).tolist(),
                            "frequencies": np.array(f).tolist()}
                           for s, d, f in zip(request["path"], bands.distances, bands.frequencies)]

    mesh = [int(m) for m in request["mesh"]]
    phonon.run_mesh(mesh, is_gamma_center=True)
    frequencies = phonon.mesh.frequencies
    answer["mesh"] = {"divisions": mesh, "points": int(len(frequencies)), "lowest": float(frequencies.min()),
                      "highest": float(frequencies.max())}
    phonon.run_total_dos()
    dos = phonon.total_dos
    answer["dos"] = {"frequencies": np.array(dos.frequency_points).tolist(), "total": np.array(dos.dos).tolist()}
    # thermal properties only mean something without imaginary modes on the mesh (Phonopy leaves them out)
    t = request["temperatures"]
    # modes below the cutoff are left out: the three translations at the zone centre, whose frequency is zero but
    # for rounding. Without it older versions of Phonopy count them when rounding leaves them above zero (0.1 per
    # cent of the entropy of silicon on a 16 x 16 x 16 mesh), the versions of today do not
    phonon.run_thermal_properties(t_min=t["from"], t_max=t["to"], t_step=t["step"], cutoff_frequency=THERMAL_CUTOFF)
    # as a dictionary: the object behind it has its numbers under other names in older versions
    thermal = phonon.get_thermal_properties_dict()
    answer["thermal_cutoff"] = THERMAL_CUTOFF
    answer["thermal"] = {name: np.array(field(thermal, name, "the thermal properties of Phonopy")).tolist()
                         for name in ("temperatures", "free_energy", "entropy", "heat_capacity")}

    # the zone centre: frequencies, and their representations where Phonopy can name them
    phonon.run_qpoints([[0.0, 0.0, 0.0]], with_eigenvectors=True)
    gamma = {"frequencies": np.array(phonon.qpoints.frequencies[0]).tolist()}
    if born is not None:
        gamma["infrared"] = infrared(phonon, born_primitive, nac_factor, born.get("dielectric"))
        gamma["infrared"]["sum_rule_removed"] = mean.tolist()
    if derivatives is not None:
        gamma["raman"] = raman(phonon, raman_primitive)
        gamma["raman"]["sum_rule_removed"] = raman_mean.tolist()
    if born is not None and born.get("dielectric") is not None:
        # the limit of small wave vectors along each reciprocal vector of the primitive cell and along the
        # Cartesian axes: the frequencies with the field of the longitudinal modes
        reciprocal = np.linalg.inv(np.array(phonon.primitive.cell, dtype=float))  # columns: the vectors over 2 pi
        towards = [("b1", [1.0, 0.0, 0.0]), ("b2", [0.0, 1.0, 0.0]), ("b3", [0.0, 0.0, 1.0])]
        for name, axis in (("x", [1.0, 0.0, 0.0]), ("y", [0.0, 1.0, 0.0]), ("z", [0.0, 0.0, 1.0])):
            towards.append((name, (np.linalg.inv(reciprocal) @ np.array(axis)).tolist()))
        limits = []
        for name, direction in towards:
            phonon.run_qpoints([[0.0, 0.0, 0.0]], nac_q_direction=direction)
            limits.append({"towards": name, "direction": [float(x) for x in direction],
                           "frequencies": np.array(phonon.qpoints.frequencies[0]).tolist()})
        answer["lo_to"]["limits"] = limits
        phonon.run_qpoints([[0.0, 0.0, 0.0]])
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # run_irreps in the versions of today, set_irreps before
            (phonon.run_irreps if hasattr(phonon, "run_irreps") else phonon.set_irreps)([0.0, 0.0, 0.0])
        irreps = phonon.irreps
        of_irreps = np.array(first(irreps, "frequencies", "_freqs"), dtype=float)
        labels = getattr(irreps, "_ir_labels", None)
        allowed = activity(irreps)
        gamma["point_group"] = getattr(irreps, "_pointgroup_symbol", None)
        # the three modes of a uniform translation have no frequency and are seen in no spectrum
        acoustic = set(int(i) for i in np.argsort(np.abs(of_irreps))[:3])
        gamma["sets"] = []
        for n, indices in enumerate(first(irreps, "band_indices", "get_band_indices", "_degenerate_sets")):
            translation = all(int(i) in acoustic for i in indices)
            gamma["sets"].append({"modes": [int(i) for i in indices],
                                  "frequency": float(np.mean(of_irreps[list(indices)])),
                                  "label": None if labels is None or labels[n] is None else str(labels[n]),
                                  "acoustic": translation,
                                  "infrared": allowed[n][0] and not translation,
                                  "raman": allowed[n][1] and not translation})
            if "infrared" in gamma:
                gamma["sets"][-1]["intensity"] = float(sum(gamma["infrared"]["modes"][int(i)]["intensity"] for i in indices))
            if "raman" in gamma:
                gamma["sets"][-1]["raman_activity"] = float(sum(gamma["raman"]["modes"][int(i)]["activity"] for i in indices))
    except Exception as error:  # the representations are an extra: the frequencies stand without them
        gamma["no_representations"] = str(error) or type(error).__name__
    answer["gamma"] = gamma
    return answer


def main():
    with open(sys.argv[1]) as source:
        request = json.load(source)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            answer = {"displacements": displacements, "born": born_displacements, "results": results}[request["task"]](request)
        answer["versions"] = versions()
    except Exception as error:
        # the function of this file in which it happened, for the message; the whole way there for the record
        frames = [f for f in traceback.extract_tb(error.__traceback__) if f.filename == __file__]
        where = f"{frames[-1].name}, line {frames[-1].lineno} of {frames[-1].filename.rsplit('/', 1)[-1]}" if frames else None
        message = f"Phonopy is not installed for this Python ({error})" if isinstance(error, ImportError) else f"{type(error).__name__}: {error}"
        answer = {"error": message, "task": request.get("task"), "exception": type(error).__name__, "where": where,
                  "traceback": traceback.format_exc(), "versions": versions()}
    with open(sys.argv[2], "w") as target:
        json.dump(answer, target)
    return 1 if "error" in answer else 0


if __name__ == "__main__":
    sys.exit(main())
