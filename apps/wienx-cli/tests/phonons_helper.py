"""Tests of the Phonopy helper of WienX (crates/application/wienx-workflow/src/phonons.py) with the Phonopy of the
Python that runs this file: `python phonons_helper.py HELPER REQUESTS WORKDIR`.

REQUESTS is validation/golden/phonopy_requests: the unit cells of silicon and wurtzite ZnO and the forces of finished
calculations of WienX. The numbers expected here are those of Phonopy 4.16.0 with spglib 2.8.0, with which the
calculations were validated (SCIENTIFIC_VALIDATION.md); validation/compare_phonopy_versions.py compares versions.
Prints one line per test and "passed N"; ends with a traceback at the first failure.
"""
import importlib.util
import json
import os
import pathlib
import subprocess
import sys
import types

import numpy as np

helper_path, requests, work = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
spec = importlib.util.spec_from_file_location("phonons", helper_path)
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)
asked = lambda case, task: json.loads((requests / case / f"{task}.json").read_text())
passed = 0


def done(name):
    global passed
    passed += 1
    print(f"ok {name}", flush=True)


def raises(function, *words):
    try:
        function()
    except RuntimeError as error:
        assert all(word in str(error) for word in words), str(error)
        return
    raise AssertionError("no error")


# 1. Phonopy is there, and says what it is
found = helper.versions()
assert found["phonopy"] and found["spglib"] and found["numpy"] and found["python"] == sys.version.split()[0], found
done(f"initialization: Phonopy {found['phonopy']}, spglib {found['spglib']}, numpy {found['numpy']}")

# 2. the unit cell as Phonopy takes it
si = asked("si", "displacements")
cell = helper.cell_of(si)
assert np.allclose(cell.cell, si["lattice"]) and np.allclose(cell.scaled_positions, si["positions"])
assert list(cell.numbers) == si["numbers"] == [14] * 8 and list(cell.symbols) == ["Si"] * 8
assert np.allclose(cell.masses, 28.0855, atol=1e-3) and abs(abs(np.linalg.det(cell.cell)) - 5.4307 ** 3) < 0.05
zno = helper.cell_of(asked("zno", "displacements"))
assert sorted(set(zno.symbols)) == ["O", "Zn"] and len(zno.numbers) == 4
done("structure conversion: lattice, positions, species and masses of silicon and ZnO")

# 3. a symmetry dataset of either kind: a dictionary (spglib up to 2.4), an object (from 2.5), one read by key only
entries = {"equivalent_atoms": [0, 0, 2], "international": "Fd-3m", "rotations": [1, 2]}


class ByKeyOnly:
    def __getitem__(self, key):
        return entries[key]


for kind in (dict(entries), types.SimpleNamespace(**entries), ByKeyOnly()):
    assert helper.field(kind, "equivalent_atoms") == [0, 0, 2] and helper.field(kind, "international") == "Fd-3m"
raises(lambda: helper.field(None, "equivalent_atoms"), "was not found")
raises(lambda: helper.field(dict(entries), "wyckoffs"), "no entry 'wyckoffs'", "equivalent_atoms, international, rotations")
raises(lambda: helper.field(types.SimpleNamespace(**entries), "wyckoffs"), "no entry 'wyckoffs'", "SimpleNamespace", "international")
assert helper.first(types.SimpleNamespace(old=lambda: 3), "new", "old") == 3
raises(lambda: helper.first(types.SimpleNamespace(), "new", "old"), "none of new, old")
done("symmetry dataset: read as a dictionary, as an object and by key; a missing one and a missing entry are named")

# 4. the atoms that symmetry makes equivalent, from spglib itself, whatever it returns
whole = helper.symmetry_of(cell, 1e-5, "silicon")
assert whole["space_group"] == "Fd-3m" and whole["operations"] == 192 and len(set(whole["equivalent"])) == 1, whole
done(f"equivalent atoms: the eight atoms of silicon are one, space group {whole['space_group']}, {whole['operations']} operations")

# 5. to 7. supercell and displacements
os.makedirs(work, exist_ok=True)
os.chdir(work)
answer = helper.displacements(dict(si, supercell=[2, 2, 1]))
cells = answer["supercell"]
assert len(cells["numbers"]) == 32 and np.allclose(cells["lattice"], np.diag([2, 2, 1]) @ np.array(si["lattice"]))
assert sorted(set(cells["unit_atom"])) == list(range(8)) and all(cells["unit_atom"].count(i) == 4 for i in range(8))
inside = np.array(cells["positions"])
assert inside.shape == (32, 3) and len({tuple(np.round(p % 1.0, 6)) for p in inside}) == 32
done("supercell: 2 x 2 x 1 of silicon has 32 different atoms on the lattice asked for, four images of every atom")
assert answer["space_group"] == "Fd-3m" and answer["primitive_atoms"] == 2 and len(answer["displacements"]) == 1
moved = answer["displacements"][0]
assert abs(np.linalg.norm(moved["vector"]) - si["distance"]) < 1e-12 and len(moved["equivalent"]) == 32
shift = (np.array(moved["positions"]) - inside + 0.5) % 1.0 - 0.5
assert np.count_nonzero(np.abs(shift).max(axis=1) > 1e-9) == 1 and np.allclose(shift[moved["atom"]] @ np.array(cells["lattice"]), moved["vector"])
assert len(set(moved["equivalent"])) > 1 and moved["operations"] < 192 and pathlib.Path("phonopy_disp.yaml").exists()
four = helper.displacements(asked("zno", "displacements"))
assert four["space_group"] == "P6_3mc" and len(four["displacements"]) == 4
assert len({(d["atom"], tuple(np.round(d["vector"], 9))) for d in four["displacements"]}) == 4
done("displacements: one for silicon (one atom moved by the distance, which lowers the symmetry), four different ones for ZnO")
born = helper.born_displacements(asked("zno", "born"))
assert len(born["images"]) == 4 and all(len(c["site_rotations"]) >= 1 for c in born["displacements"])
vectors = [tuple(np.round(c["vector"], 9)) for c in born["displacements"]]
assert all(tuple(-x for x in v) in vectors for v in vectors)
done(f"displaced unit cells for charges and Raman activities: {len(vectors)} for ZnO, forth and back")

# 7. and 8. forces and force constants
helper.displacements(si)
request = asked("si", "results")
raises(lambda: helper.results(dict(request, forces=[])), "0 sets of forces for 1 displaced supercells")
broken = json.loads(json.dumps(request))
broken["forces"][0][3][1] = float("nan")
raises(lambda: helper.results(broken), "not a number")
done("force dataset: missing forces and forces that are not numbers are refused, no force constants are made of them")
result = helper.results(request)
import phonopy

again = phonopy.load("phonopy_params.yaml", produce_fc=False, symprec=1e-5)
constants = np.array(again.force_constants)
assert constants.shape[1:] == (8, 3, 3) and constants.shape[0] in (2, 8), constants.shape
assert np.abs(constants.sum(axis=1)).max() < 1e-6 * np.abs(constants).max(), "the acoustic sum rule"
assert pathlib.Path("FORCE_SETS").exists() and max(result["drift"]) < 1e-2
done(f"force constants: {constants.shape[0]} x 8 blocks of 3 x 3, their sum over the atoms vanishes; FORCE_SETS written")

# 9. and 10. what is made of them
gamma = result["gamma"]["frequencies"]
assert max(abs(f) for f in gamma[:3]) < 1e-3 and all(abs(f - 15.4497) < 2e-3 for f in gamma[3:]), gamma
assert [s["label"] for s in result["gamma"]["sets"]] == ["T1u", "T2g"] and result["gamma"]["sets"][1]["raman"] is True
bands = result["bands"]
assert len(bands) == len(request["path"]) and all(len(b["frequencies"]) == s["points"] and len(b["frequencies"][0]) == 6 for b, s in zip(bands, request["path"]))
at_gamma = [b["frequencies"][0] for b, s in zip(bands, request["path"]) if s["from"] == [0.0, 0.0, 0.0]]
assert at_gamma and np.allclose(at_gamma[0], gamma, atol=1e-6)
assert result["mesh"]["lowest"] > -1e-3 and abs(result["mesh"]["highest"] - 15.4497) < 2e-3
done(f"dispersion: {len(bands)} segments of six branches, the optical mode at {gamma[5]:.4f} THz (T2g), no imaginary frequency")
dos = result["dos"]
modes = float(np.trapezoid(dos["total"], dos["frequencies"]) if hasattr(np, "trapezoid") else np.trapz(dos["total"], dos["frequencies"]))
assert abs(modes - 6.0) < 0.1, modes
thermal = result["thermal"]
assert thermal["temperatures"][0] == 0.0 and abs(thermal["entropy"][0]) < 1e-9 and result["thermal_cutoff"] == 0.01
# far above the Debye temperature the heat capacity is 3 R per atom
assert 0.95 * 49.89 < thermal["heat_capacity"][-1] < 49.89, thermal["heat_capacity"][-1]
done(f"density of states and thermal properties: {modes:.2f} modes under the curve for 6, heat capacity {thermal['heat_capacity'][-1]:.2f} J/(K mol) at {thermal['temperatures'][-1]:.0f} K below 3 R per atom")
# in the directory where silicon was calculated: its FORCE_SETS, of another cell, lies here and must not be read,
# and neither a file BORN that this calculation did not write
assert pathlib.Path("FORCE_SETS").read_text().split()[0] == "8"
pathlib.Path("BORN").write_text("14.4\n 9 0 0 0 9 0 0 0 9\n 5 0 0 0 5 0 0 0 5\n -5 0 0 0 -5 0 0 0 -5\n")
helper.displacements(asked("zno", "displacements"))
polar = helper.results(asked("zno", "results"))
assert "lo_to" not in polar and pathlib.Path("FORCE_SETS").read_text().split()[0] == "4"
expected = [2.6207, 2.6207, 7.5345, 10.9651, 11.9251, 11.9251, 12.8807, 12.8807, 15.8846]
assert np.allclose(polar["gamma"]["frequencies"][3:], expected, atol=2e-3), polar["gamma"]["frequencies"]
assert [s["label"] for s in polar["gamma"]["sets"] if not s["acoustic"]] == ["E2", "B1", "A1", "E1", "E2", "B1"]
active = [round(line["activity"], 2) for line in polar["gamma"]["raman"]["lines"] if not line["acoustic"]]
assert active == [3.31, 0.0, 5.54, 1.17, 5.59, 0.0], active
strong = [round(line["intensity"], 3) for line in polar["gamma"]["infrared"]["lines"] if not line["acoustic"]]
assert strong[0] == 0.0 and strong[2] > 0.5 and strong[3] > 0.5 and strong[5] == 0.0, strong
done("ZnO after silicon in one directory: the files of the earlier calculation are not read; frequencies, representations, Raman activities and infrared intensities at the zone centre")

# when a task fails, the answer says where and with what
(work / "bad.json").write_text(json.dumps({"task": "displacements", "numbers": [14], "lattice": [[1, 0, 0], [0, 1, 0]], "positions": [[0, 0, 0]],
                                             "supercell": [1, 1, 1], "primitive": [[1, 0, 0], [0, 1, 0], [0, 0, 1]], "distance": 0.01}))
out = subprocess.run([sys.executable, str(helper_path), "bad.json", "bad_answer.json"], cwd=work, capture_output=True, text=True)
failure = json.loads((work / "bad_answer.json").read_text())
assert out.returncode == 1 and failure["task"] == "displacements" and failure["exception"] and "Traceback" in failure["traceback"]
assert failure["versions"]["phonopy"] == found["phonopy"] and failure["error"].startswith(failure["exception"])
done(f"a failure is reported with its task, exception ({failure['exception']}), traceback and versions")
print(f"passed {passed}")
