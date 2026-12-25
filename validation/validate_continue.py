#!/usr/bin/env python3
"""A calculation that is killed and continued must end where the uninterrupted one ends.

    WIENX_BIN=/path/to/wienx validation/validate_continue.py STRUCT WORKDIR [options of calculate ...]

Runs `wienx calculate` once to its end, then again several times with the process killed (SIGKILL, as a
crash or a power cut ends it) at different moments: at three steps of the initialisation, and in each of
the first iterations at a different point. Each killed run is continued with `-continue` (killed again where a second
moment is given) and must converge. Compared with the uninterrupted run: the total energy (the limit of the
convergence test decides what is the same), and for a kill in the initialisation the whole case.scf, which
must be identical but for its two lines of labels (directory and time) because everything is done again.
"""
import json, os, shutil, signal, subprocess, sys, time

wienx = os.environ.get("WIENX_BIN", "wienx")
struct, work, options = sys.argv[1], sys.argv[2], sys.argv[3:]
options = options or ["-sgroup", "-init", "-prec", "1", "-scf", "-ec", "0.00001", "-cc", "0.0001"]
limit = float(options[options.index("-ec") + 1]) if "-ec" in options else 1e-4


def start(name, go_on):
    d = os.path.join(work, name, "case")
    if not go_on:
        shutil.rmtree(os.path.join(work, name), ignore_errors=True)
        os.makedirs(d)
        shutil.copy(struct, os.path.join(d, "case.struct"))
    log = open(os.path.join(work, name, "log.txt"), "a")
    words = [wienx, "calculate", "case", "-events", "../events.jsonl"] + (["-continue"] if go_on else []) + options
    return subprocess.Popen(words, cwd=d, stdout=log, stderr=log)


def events(name):
    try:
        lines = open(os.path.join(work, name, "events.jsonl")).read().splitlines()
    except FileNotFoundError:
        return []
    out = []
    for line in lines:
        try:
            out.append(json.loads(line))
        except ValueError:
            pass  # the line that was being written when the process was killed
    return out


def run(name, kills):
    """kills: moments (stage, iteration, program) at which the process is killed, one per start."""
    go_on = False
    for moment in list(kills) + [None]:
        seen = len(events(name)) if go_on else 0  # a first start clears the directory
        process = start(name, go_on)
        go_on = True
        if moment is None:
            process.wait()
            return process.returncode
        while process.poll() is None:
            new = events(name)[seen:]
            if reached(name, new, moment):
                process.send_signal(signal.SIGKILL)
                process.wait()
                break
            time.sleep(0.005)
        else:
            sys.exit(f"{name}: the run ended before the moment {moment} came")


def reached(name, new, moment):
    stage, iteration, program = moment
    if stage == "init":
        # the steps of the initialisation are not in the record of events; the output names them
        return f"init: {program}" in open(os.path.join(work, name, "log.txt"), errors="replace").read()
    cycle = None
    for e in new:
        if e.get("event") == "cycle":
            cycle = e["number"]
        if cycle == iteration and e.get("event") == "program" and e.get("name") == program and e.get("state") == "started":
            return True
    return False


def outcome(name):
    all_events = events(name)
    end = [e for e in all_events if e.get("event") == "end"][-1]
    iterations = [e for e in all_events if e.get("event") == "iteration"]
    numbers = [e["number"] for e in iterations]
    return end, iterations, numbers


code = run("whole", [])
end, iterations, numbers = outcome("whole")
if code != 0 or end.get("result") != "converged":
    sys.exit(f"the uninterrupted run did not converge: {end}")
energy = float(end["energy"])
print(f"uninterrupted: {len(iterations)} iterations, {end['energy']} Ry; energies are the same within {limit:g} Ry")


def record(name):
    lines = open(os.path.join(work, name, "case", "case.scf")).read().splitlines()
    return [line for line in lines if not line.startswith(":LABEL")]


whole_scf = record("whole")

cases = [
    ("init_nn", [("init", 0, "nn")]),
    ("init_lstart", [("init", 0, "lstart")]),
    ("init_dstart", [("init", 0, "dstart")]),
    ("lapw0_1", [("scf", 1, "lapw0")]),
    ("lapw1_1", [("scf", 1, "lapw1")]),
    ("lapw2_2", [("scf", 2, "lapw2")]),
    ("lcore_3", [("scf", 3, "lcore")]),
    ("mixer_3", [("scf", 3, "mixer")]),
    ("twice", [("scf", 2, "lapw1"), ("scf", 4, "mixer")]),
]
bad = 0
for name, kills in cases:
    code = run(name, kills)
    end, iterations, numbers = outcome(name)
    kept = [e.get("initialisation") for e in events(name) if e.get("event") == "continued"]
    problems = []
    if code != 0 or end.get("result") != "converged":
        problems.append(f"did not converge (exit {code}, {end})")
    else:
        difference = abs(float(end["energy"]) - energy)
        if difference > limit:
            problems.append(f"energy differs by {difference:.2e} Ry")
        if numbers != list(range(1, len(numbers) + 1)):
            problems.append(f"iterations are numbered {numbers}")
        if kills[0][0] == "init":
            same = record(name) == whole_scf
            if kept != ["repeated"] or not same:
                problems.append(f"initialisation {kept}, case.scf {'identical' if same else 'different'}")
        elif any(k != "kept" for k in kept):
            problems.append(f"initialisation {kept}")
    left = [f for f in os.listdir(os.path.join(work, name, "case")) if f.endswith(".writing")]
    bad += bool(problems)
    what = "; ".join(problems) if problems else "same"
    print(f"{name:11s} killed at {kills}: {len(numbers)} iterations, {end.get('energy')} Ry, "
          f"difference {float(end.get('energy', 'nan')) - energy:+.2e}, initialisation {kept}: {what}"
          + (f" (left behind: {left})" if left else ""))
print(f"{len(cases)} interrupted runs, {bad} not as the uninterrupted one")
sys.exit(1 if bad else 0)
