#!/usr/bin/env python3
"""The estimate of `wienx estimate` against the measured memory of whole calculations.

    WIENX_BIN=/path/to/wienx validation/validate_memory.py WORKDIR [FILTER]

Each case is a calculation from its struct file. First `wienx init case ...` and `wienx estimate case`; then
`wienx calculate case -init ... -scf -i 1` (initialisation and one iteration: every iteration runs the same
programs on the same problem) under `/usr/bin/time`, which gives the largest resident memory of the process,
with the environment a job of the application has. A calculation that the engine cannot do (a method that is
not migrated, a struct file in the old format) or that takes longer than TIMEOUT seconds (default 900) is
listed and left out.

The script keeps within JOBS x CAP_MIB of memory (defaults 3 and 2048): a calculation whose estimate is above
CAP_MIB / 1.5 is not started, and every process is watched and ended when it holds more than CAP_MIB (that
counts as a failure of the estimate, which had said it would fit). Do not raise them beyond what the machine
has free: without this, calculations of unknown size have exhausted a machine.

On small cells lapw0 holds the most, whatever lapw1 and lapw2 do. So that their part of the estimate is
tested too, lapw1 and lapw2 are then run once more, each alone as a process of its own, and their memory is
compared with what the estimate says for them.

Cases:
  fit       the example struct files of WIEN2k with 8 k-points: the allowances of the estimate (the megabytes
            that are not counted array by array) were fitted to the programs of these, run one by one
  kpoints   the same files with 400 k-points: the eigenvectors of all k-points are held in memory
  basis     the same files with a smaller basis (RKmax 5) and 30 k-points
  spin      the magnetic ones among them, spin-polarized (init -sp) with 30 k-points

Printed: measured and estimated megabytes of the whole calculation, their ratio, which program the estimate
takes as the largest, and the ratios for lapw1 and lapw2 alone; at the end the ratios of each group. The exit
status is 1 if an estimate of a whole calculation is outside 0.75 to 1.5 of the measurement. For the
programs alone no limit is set: where they hold a few megabytes, the ratio says little.
"""
import os, re, shutil, signal, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor

here = os.path.dirname(os.path.abspath(__file__))
wienx = os.environ.get("WIENX_BIN", "wienx")
work, only = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "")
timeout = int(os.environ.get("TIMEOUT", "900"))
# Above the measurement is the safe side: with several k-points at a time lapw1 holds the matrices of all of
# them only if the moments in which each holds three coincide, and the estimate counts on that.
LOW, HIGH = 0.75, 1.5
CAP = int(os.environ.get("CAP_MIB", "2048")) << 20
# as the job manager starts the engine (wienx-jobs): two threads here, so that several run side by side
# the threads of the engine (THREADS in the environment, default 2): lapw1 works on that many k-points at the
# same time and the estimate counts on it, so the estimate is asked in the same environment
ENV = dict(os.environ, OMP_NUM_THREADS=os.environ.get("THREADS", "2"), MALLOC_MMAP_THRESHOLD_="1048576")


# the magnetic ones among the examples, for spin-polarized calculations
SPIN = ("coo", "cr2o3", "fe2p", "fe4n", "fecl2", "fef2", "yfe2")

def cases():
    out = []
    examples = os.path.realpath(f"{here}/../../wien2k-src/example_struct_files")
    for f in sorted(os.listdir(examples)):
        if f.endswith(".struct"):
            text = open(f"{examples}/{f}", encoding="latin-1").read()
            name = f[:-7].lower()
            out.append((f"fit_{name}", "fit", text, ["-numk", "8"]))
            out.append((f"kpoints_{name}", "kpoints", text, ["-numk", "400"]))
            out.append((f"basis_{name}", "basis", text, ["-numk", "30", "-rkmax", "5"]))
            if name in SPIN: out.append((f"spin_{name}", "spin", text, ["-sp", "-numk", "30"]))
    return [c for c in out if only in c[0]]


def resident(pid):
    """Resident memory in bytes of a process and those it started."""
    total = 0
    try:
        for line in open(f"/proc/{pid}/status"):
            if line.startswith("VmRSS:"):
                total = int(line.split()[1]) * 1024
        for child in open(f"/proc/{pid}/task/{pid}/children").read().split():
            total += resident(child)
    except OSError:
        pass
    return total


def watched(words, d):
    """Runs a command under /usr/bin/time; ended when it takes too long or holds more than the cap.

    Returns (exit status, largest resident memory in bytes, standard output, standard error) or a reason."""
    process = subprocess.Popen(["/usr/bin/time", "-f", "@@ %M", *words], cwd=d, env=ENV, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=True, start_new_session=True)
    reason, begun = [], time.time()

    def watch():
        while process.poll() is None:
            if resident(process.pid) > CAP:
                reason.append(f"held more than the cap of {CAP >> 20} MiB")
            elif time.time() - begun > timeout:
                reason.append(f"longer than {timeout} s")
            if reason:
                os.killpg(process.pid, signal.SIGKILL)
                return
            time.sleep(0.2)

    watcher = threading.Thread(target=watch)
    watcher.start()
    output, errors = process.communicate()
    watcher.join()
    if reason:
        return reason[0]
    peak = re.search(r"@@ (\d+)", errors)
    return process.returncode, int(peak.group(1)) * 1024 if peak else 0, output, errors


def last_line(errors, status):
    lines = [l for l in errors.splitlines() if l.strip() and not l.startswith(("@@", "Command exited"))]
    return (lines[-1] if lines else f"exit status {status}")[:110]


def run(case):
    name, group, text, options = case
    d = f"{work}/{name}"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    open(f"{d}/case.struct", "w", encoding="latin-1").write(text)
    # the initialisation alone, so that the estimate can be asked before anything large is started
    first = watched([wienx, "init", "case", *options], d)
    if isinstance(first, str):
        return name, group, None, f"initialisation: {first}", False
    if first[0] != 0:
        return name, group, None, last_line(first[3], first[0]), False
    told = subprocess.run([wienx, "estimate", "case"], cwd=d, env=ENV, capture_output=True, text=True)
    if told.returncode != 0:
        return name, group, None, f"no estimate: {told.stderr.strip()[:90]}", False
    estimated = int(re.search(r"\((\d+) bytes\)", told.stdout).group(1))
    if estimated > CAP / HIGH:
        return name, group, None, f"estimated {estimated >> 20} MiB, too large for the cap of {CAP >> 20} MiB", False
    open(f"{d}/case.struct", "w", encoding="latin-1").write(text)
    whole = watched([wienx, "calculate", "case", "-init", *options, "-scf", "-i", "1"], d)
    if isinstance(whole, str):
        # more than the cap although the estimate was below it: the estimate failed
        return name, group, None, f"estimated {estimated >> 20} MiB, {whole}", "cap" in whole
    # 1: one iteration is not a converged calculation; that is what was asked for
    if whole[0] != 1:
        return name, group, None, last_line(whole[3], whole[0]), False
    measured = whole[1]
    parts = {m.group(1): int(m.group(2)) for m in re.finditer(r"^  (\w+): (\d+) MiB", told.stdout, re.M)}
    largest = max(parts, key=parts.get)
    alone = {}
    complex_case = ["-c"] if os.path.exists(f"{d}/case.in1c") and not os.path.exists(f"{d}/case.in1") else []
    for program in ("lapw1", "lapw2"):
        one = watched([wienx, program, "case", *complex_case], d)
        if isinstance(one, str) or one[0] != 0:
            break
        alone[program] = (one[1] / 2**20, parts[program])
    return name, group, (measured, estimated, largest, told.stdout.strip().splitlines()[-1], alone), "", False


def main():
    os.makedirs(work, exist_ok=True)
    todo = cases()
    ratios, programs, left_out, bad = {}, {}, 0, 0
    with ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for name, group, result, reason, failed in pool.map(run, todo):
            if result is None:
                left_out += 1
                bad += failed
                print(f"{name:28s} left out: {reason}", flush=True)
                continue
            measured, estimated, largest, basis, alone = result
            ratio = estimated / measured
            ratios.setdefault(group, []).append(ratio)
            for program, (held, told) in alone.items():
                programs.setdefault(program, []).append((told / held, held, name))
            mark = "" if LOW <= ratio <= HIGH else "   <-- outside"
            bad += bool(mark)
            parts = "".join(f", {program} alone {held:.0f}/{told} MiB" for program, (held, told) in alone.items())
            print(f"{name:28s} measured {measured / 2**20:7.0f} MiB, estimated {estimated / 2**20:7.0f} MiB, ratio {ratio:4.2f} "
                  f"({largest}{parts}; {basis[6:]}){mark}", flush=True)
    for group, values in ratios.items():
        values.sort()
        inside = sum(0.9 <= v <= 1.1 for v in values)
        print(f"{group}: {len(values)} calculations, estimate over measurement {values[0]:.2f} to {values[-1]:.2f}, "
              f"median {values[len(values) // 2]:.2f}, {inside} within 10 %")
    for program, values in programs.items():
        # where a program holds little, its fixed part decides; the formula shows where it holds much
        for label, chosen in (("all", values), ("holding 64 MiB or more", [v for v in values if v[1] >= 64])):
            if chosen:
                chosen = sorted(chosen)
                print(f"{program} alone, {label}: {len(chosen)} runs, estimate over measurement {chosen[0][0]:.2f} ({chosen[0][2]}) "
                      f"to {chosen[-1][0]:.2f} ({chosen[-1][2]}), median {chosen[len(chosen) // 2][0]:.2f}")
    print(f"{sum(map(len, ratios.values()))} compared, {left_out} left out, {bad} outside {LOW} to {HIGH}")
    return 1 if bad else 0


sys.exit(main())
