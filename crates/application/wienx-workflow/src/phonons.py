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
import warnings

import numpy as np


def cell_of(request):
    from phonopy.structure.atoms import PhonopyAtoms

    return PhonopyAtoms(numbers=request["numbers"], cell=np.array(request["lattice"], dtype=float),
                        scaled_positions=np.array(request["positions"], dtype=float))


def displacements(request):
    import phonopy
    import spglib
    from phonopy import Phonopy

    tolerance = request.get("symmetry_tolerance", 1e-5)
    phonon = Phonopy(cell_of(request), supercell_matrix=np.diag(request["supercell"]),
                     primitive_matrix=np.array(request["primitive"], dtype=float), symprec=tolerance)
    phonon.generate_displacements(distance=request["distance"])
    phonon.save("phonopy_disp.yaml")
    supercell = phonon.supercell
    cells = []
    for row, displaced in zip(phonon.displacements, phonon.supercells_with_displacements):
        data = spglib.get_symmetry_dataset((displaced.cell, displaced.scaled_positions, displaced.numbers), symprec=tolerance)
        if data is None:
            raise RuntimeError("the symmetry of a displaced supercell was not found")
        cells.append({
            "atom": int(row[0]),
            "vector": [float(x) for x in row[1:4]],
            "positions": displaced.scaled_positions.tolist(),
            "equivalent": [int(i) for i in data.equivalent_atoms],
            "space_group": data.international,
            "operations": len(data.rotations),
        })
    return {
        "phonopy": phonopy.__version__,
        "space_group": phonon.symmetry.dataset.international,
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
    import spglib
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
    rotations = symmetry.symmetry_operations["rotations"]
    translations = symmetry.symmetry_operations["translations"]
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
        data = spglib.get_symmetry_dataset((displaced.cell, displaced.scaled_positions, displaced.numbers), symprec=tolerance)
        if data is None:
            raise RuntimeError("the symmetry of a displaced cell was not found")
        atom = int(row[0])
        cells.append({
            "atom": atom,
            "vector": [float(x) for x in row[1:4]],
            "positions": displaced.scaled_positions.tolist(),
            "equivalent": [int(i) for i in data.equivalent_atoms],
            "space_group": data.international,
            "operations": len(data.rotations),
            "site_rotations": [cartesian(r).tolist() for r in symmetry.get_site_symmetry(atom)],
        })
    return {"phonopy": phonopy.__version__, "space_group": symmetry.dataset.international, "lattice": lattice.tolist(),
            "images": images, "displacements": cells}


def activity(irreps):
    """Which sets of degenerate modes the selection rules allow in infrared absorption and in Raman scattering:
    whether their representation is contained in that of a vector, and in that of a symmetric tensor."""
    rotations = np.array(irreps.conventional_rotations, dtype=float)
    vector = np.array([np.trace(r) for r in rotations])
    tensor = np.array([(np.trace(r) ** 2 + np.trace(r @ r)) / 2 for r in rotations])
    out = []
    for characters in np.array(irreps.characters):
        contained = lambda other: abs(np.sum(np.conj(characters) * other)) / len(rotations) > 0.5
        out.append((bool(contained(vector)), bool(contained(tensor))))
    return out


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


def results(request):
    import phonopy
    from phonopy.file_IO import write_FORCE_SETS

    phonon = phonopy.load("phonopy_disp.yaml", produce_fc=False, symprec=request.get("symmetry_tolerance", 1e-5))
    forces = [np.array(f, dtype=float) for f in request["forces"]]
    atoms = len(phonon.supercell)
    if len(forces) != len(phonon.displacements) or any(f.shape != (atoms, 3) for f in forces):
        raise RuntimeError("the forces do not belong to the displacements of phonopy_disp.yaml")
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
        try:
            from phonopy.interface.calculator import get_calculator_physical_units
            factor = get_calculator_physical_units("vasp").nac_factor
        except ImportError:
            from phonopy.interface.calculator import get_default_physical_units
            factor = get_default_physical_units("vasp")["nac_factor"]
        born_primitive, nac_factor = primitive, float(factor)
        if born.get("dielectric") is not None:
            phonon.nac_params = {"born": primitive, "dielectric": np.array(born["dielectric"], dtype=float), "factor": float(factor)}
            phonon.save("phonopy_params.yaml", settings={"force_sets": True, "force_constants": True})
            answer["lo_to"] = {"sum_rule_removed": mean.tolist()}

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
    phonon.run_thermal_properties(t_min=t["from"], t_max=t["to"], t_step=t["step"])
    thermal = phonon.thermal_properties
    answer["thermal"] = {"temperatures": np.array(thermal.temperatures).tolist(),
                         "free_energy": np.array(thermal.free_energy).tolist(),
                         "entropy": np.array(thermal.entropy).tolist(),
                         "heat_capacity": np.array(thermal.heat_capacity).tolist()}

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
            phonon.run_irreps([0.0, 0.0, 0.0])
        irreps = phonon.irreps
        labels = getattr(irreps, "_ir_labels", None)
        allowed = activity(irreps)
        gamma["point_group"] = getattr(irreps, "_pointgroup_symbol", None)
        # the three modes of a uniform translation have no frequency and are seen in no spectrum
        acoustic = set(int(i) for i in np.argsort(np.abs(np.array(irreps.frequencies)))[:3])
        gamma["sets"] = []
        for n, indices in enumerate(irreps.band_indices):
            translation = all(int(i) in acoustic for i in indices)
            gamma["sets"].append({"modes": [int(i) for i in indices],
                                  "frequency": float(np.mean(np.array(irreps.frequencies)[list(indices)])),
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
    except ImportError as error:
        answer = {"error": f"Phonopy is not installed for this Python ({error})"}
    except Exception as error:
        answer = {"error": f"{type(error).__name__}: {error}"}
    with open(sys.argv[2], "w") as target:
        json.dump(answer, target)
    return 1 if "error" in answer else 0


if __name__ == "__main__":
    sys.exit(main())
