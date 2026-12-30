#!/usr/bin/env python3
"""The Phonopy helper of WienX with several versions of Phonopy and spglib: the same answers from the same requests.

usage: compare_phonopy_versions.py WORKDIR PYTHON [PYTHON ...]

Every PYTHON is an interpreter that has Phonopy (for instance one virtual environment per row of
tools/phonopy-environments.txt). For the requests kept in validation/golden/phonopy_requests (silicon and wurtzite
ZnO: unit cell, the forces of a finished calculation of WienX, Born charges, derivatives of the polarizability)
each interpreter runs the three tasks of crates/application/wienx-workflow/src/phonons.py, and the answers are
compared between the interpreters:

 (a) displacements: supercell, displaced positions, the atoms that symmetry makes equivalent, space groups; also for a
     2 x 2 x 2 supercell, with what must hold in any version (lattice, number of atoms, length of the displacement)
 (b) born: the displaced unit cells, the operations of the sites and the images of the independent atoms
 (c) results: frequencies on the path, on the mesh and at the zone centre, density of states, thermal properties,
     representations and selection rules, infrared intensities, Raman activities; for ZnO once more with a dielectric
     tensor, for the longitudinal modes

With a dielectric tensor the frequencies away from the zone centre depend on how the version of Phonopy interpolates
the dipole-dipole part (lo_to.dipole_dipole of the answer); where two versions differ in that, those curves are
reported in a note and not judged.

Nothing here is compared with WIEN2k: Phonopy is an external program, and this script is about its versions.
"""
import copy, json, pathlib, shutil, subprocess, sys

here = pathlib.Path(__file__).resolve().parent
helper = here.parent / "crates/application/wienx-workflow/src/phonons.py"
requests = here / "golden/phonopy_requests"
if len(sys.argv) < 3:
    sys.exit(__doc__)
work = pathlib.Path(sys.argv[1]).resolve()
pythons = sys.argv[2:]
failed = []


def report(ok, text):
    print(("ok      " if ok else "DIFFERS ") + text, flush=True)
    if not ok: failed.append(text)


def ask(python, where, task, request):
    where.mkdir(parents=True, exist_ok=True)
    shutil.copy(helper, where / "phonons.py")
    (where / f"{task}.json").write_text(json.dumps(request))
    out = subprocess.run([python, "phonons.py", f"{task}.json", f"{task}_answer.json"], cwd=where, capture_output=True, text=True)
    answer = json.loads((where / f"{task}_answer.json").read_text())
    if "error" in answer or out.returncode != 0:
        sys.exit(f"{python}, {task} in {where}: {answer.get('error')}\n{answer.get('traceback', out.stderr)}")
    return answer


def apart(a, b, path=""):
    """The largest difference between the numbers of two answers, relative to their size where that is above one,
    and the first place where something else differs."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return float("inf"), f"{path}: keys {sorted(set(a) ^ set(b))}"
        return max((apart(a[k], b[k], f"{path}/{k}") for k in a), default=(0.0, ""))
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return float("inf"), f"{path}: {len(a)} and {len(b)} entries"
        return max((apart(x, y, f"{path}[{i}]") for i, (x, y) in enumerate(zip(a, b))), default=(0.0, ""))
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
        return (0.0, "") if a == b else (float("inf"), f"{path}: {a!r} and {b!r}")
    return abs(a - b) / max(1.0, abs(a), abs(b)), path


def judged(name, first, other, tolerance, said):
    d, at = apart(first, other)
    report(d <= tolerance, f"{name}: {said}: {d:.1e} apart at most{'' if d <= tolerance else ' (' + at + ')'}")


versions = {}
for case in sorted(p.name for p in requests.iterdir()):
    asked = {task: json.loads((requests / case / f"{task}.json").read_text()) for task in ("displacements", "born", "results")}
    answers = {}
    for n, python in enumerate(pythons):
        d = work / case / str(n)
        shutil.rmtree(d, ignore_errors=True)
        got = {task: ask(python, d, task, asked[task]) for task in ("displacements", "born", "results")}
        larger = dict(asked["displacements"], supercell=[2, 2, 2])
        got["larger"] = ask(python, d / "larger", "displacements", larger)
        if asked["results"].get("born") is not None:
            with_field = copy.deepcopy(asked["results"])
            with_field["born"]["dielectric"] = [[3.7, 0, 0], [0, 3.7, 0], [0, 0, 3.75]]
            shutil.copy(d / "phonopy_disp.yaml", d / "larger" / "unused.yaml")
            got["with_field"] = ask(python, d, "results", with_field)
        v = got["results"]["versions"]
        versions[python] = f"Phonopy {v['phonopy']}, spglib {v['spglib']}, numpy {v['numpy']}, Python {v['python']}"
        answers[python] = got
        # what must hold whatever the version
        cells = len(asked["displacements"]["numbers"])
        big = got["larger"]["supercell"]
        lattice = asked["displacements"]["lattice"]
        twice = max(abs(big["lattice"][i][j] - 2 * lattice[i][j]) for i in range(3) for j in range(3))
        lengths = [sum(x * x for x in c["vector"]) ** 0.5 for c in got["larger"]["displacements"]]
        report(len(big["numbers"]) == 8 * cells and twice < 1e-12 and sorted(set(big["unit_atom"])) == list(range(cells))
               and all(big["numbers"][i] == asked["displacements"]["numbers"][big["unit_atom"][i]] for i in range(8 * cells))
               and all(abs(l - asked["displacements"]["distance"]) < 1e-12 for l in lengths)
               and all(len(c["equivalent"]) == 8 * cells and len(c["positions"]) == 8 * cells for c in got["larger"]["displacements"]),
               f"{case}, {versions[python]}: a 2 x 2 x 2 supercell has {len(big['numbers'])} atoms on twice the lattice, every atom the species of the atom "
               f"of the unit cell it is an image of; {len(lengths)} displaced supercells, each with one atom moved by {asked['displacements']['distance']} angstrom "
               f"and with its equivalent atoms named (space group of the crystal {got['larger']['space_group']})")
    first = pythons[0]
    for python in pythons[1:]:
        a, b = answers[first], answers[python]
        name = f"{case}, {versions[python]} against {versions[first]}"
        strip = lambda x: {k: v for k, v in x.items() if k not in ("versions", "phonopy")}
        judged(name, strip(a["displacements"]), strip(b["displacements"]), 1e-10, "(a) supercell, displacements, equivalent atoms and space groups")
        judged(name, strip(a["larger"]), strip(b["larger"]), 1e-10, "(a) the same for a 2 x 2 x 2 supercell")
        judged(name, strip(a["born"]), strip(b["born"]), 1e-10, "(b) displaced unit cells, operations of the sites, images of the atoms")
        for which in ("results", "with_field"):
            if which not in a: continue
            x, y = a[which], b[which]
            label = "(c)" if which == "results" else "(c) with a dielectric tensor"
            for key, said, tolerance in (("bands", "frequencies along the path", 1e-6), ("mesh", "the mesh", 1e-6), ("dos", "density of states", 1e-5),
                                         ("thermal", "free energy, entropy and heat capacity", 1e-8)):
                if key not in x: continue
                kinds = (x.get("lo_to", {}).get("dipole_dipole"), y.get("lo_to", {}).get("dipole_dipole"))
                if which == "with_field" and kinds[0] != kinds[1]:
                    # not an error of the helper: Phonopy changed how it interpolates the dipole-dipole part, and says which
                    d, _ = apart(x[key], y[key])
                    print(f"note    {name}: {label} {said}: not compared, the two versions interpolate the dipole-dipole part differently "
                          f"({kinds[0]} and {kinds[1]}, which the result of each says); they are {d:.1e} apart", flush=True)
                    continue
                judged(name, x[key], y[key], tolerance, f"{label} {said}")
            gx, gy = x["gamma"], y["gamma"]
            judged(name, gx["frequencies"], gy["frequencies"], 1e-6, f"{label} frequencies at the zone centre")
            judged(name, [[s[k] for k in ("modes", "label", "acoustic", "infrared", "raman")] for s in gx.get("sets", [])],
                   [[s[k] for k in ("modes", "label", "acoustic", "infrared", "raman")] for s in gy.get("sets", [{"modes": None, "label": gy.get("no_representations"), "acoustic": None, "infrared": None, "raman": None}])],
                   0.0, f"{label} representations and selection rules ({', '.join(str(s['label']) for s in gx.get('sets', []))}; point group {gx.get('point_group')})")
            # of degenerate modes only the sums over a line do not depend on the choice of the eigenvectors
            for kind, keys in (("infrared", ("modes", "frequency", "intensity", "strength")), ("raman", ("modes", "frequency", "activity", "squares", "depolarization"))):
                if kind in gx:
                    lines = lambda g: [[l[k] for k in keys] for l in g[kind]["lines"] if not l["acoustic"]]
                    judged(name, lines(gx), lines(gy), 1e-6, f"{label} the lines of the {kind} spectrum")
            if "lo_to" in x:
                judged(name, {k: v for k, v in x["lo_to"].items() if k != "dipole_dipole"}, {k: v for k, v in y["lo_to"].items() if k != "dipole_dipole"}, 1e-6, f"{label} the longitudinal modes towards every direction")
                judged(name, gx["infrared"].get("static_dielectric"), gy["infrared"].get("static_dielectric"), 1e-6, f"{label} the static dielectric tensor")
print("all agree" if not failed else f"{len(failed)} DIFFER")
sys.exit(1 if failed else 0)
