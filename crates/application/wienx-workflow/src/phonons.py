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
        phonon.nac_params = {"born": primitive, "dielectric": np.array(born["dielectric"], dtype=float), "factor": float(factor)}
        phonon.save("phonopy_params.yaml", settings={"force_sets": True, "force_constants": True})
        answer["lo_to"] = {"sum_rule_removed": mean.tolist()}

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
    phonon.run_qpoints([[0.0, 0.0, 0.0]])
    gamma = {"frequencies": np.array(phonon.qpoints.frequencies[0]).tolist()}
    if born is not None:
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
