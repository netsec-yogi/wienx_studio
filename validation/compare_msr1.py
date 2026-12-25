#!/usr/bin/env python3
"""Replay recorded calls of the original mixer in its multisecant mode (MSR1) with `wienx mixer`.

usage: compare_msr1.py WORKDIR RECORDING [RECORDING ...]
       compare_msr1.py --stress ORIGINAL_MIXER WORKDIR RECORDING [RECORDING ...]

A RECORDING is a directory written by validation/record_mixer.sh: rec/N/in holds what the original mixer read
in its N-th call of an SCF cycle (with the state files case.broyd* of the original), rec/N/out what it wrote.
Every call is repeated from exactly the original's state, so differences do not accumulate over the cycle.

What is compared, per call:
  case.scfm   as text. Four kinds of difference are not counted, because they follow from the algorithms
              that replace LAPACK for the small matrices (DECISIONS.md D-026): the sign of the number
              after "Projection" in the :SING lines (the sign of a singular vector), the increment and the
              number of iterations in the :DTRUS line (where a bisection ends), numbers that differ in
              the last printed digit, and in the table of eigenvalues the order of the eigenvalues of SY
              (the first two columns; LAPACK returns them unsorted) and eigenvalues that are below 1e-10
              of the largest one of their column (they are rounding noise of the matrix). Likewise a :SING line
              whose weight is below 1e-20 in both files: a direction that the filter removes. A fifth kind
              follows from those: the note ":VSNew: Total Rescaling   1.00000000", which is printed when
              the norm of the mixed density is off by more than 1e-14 and so depends on its last bits.
  case.clmsum as numbers: the largest difference, relative to the largest number of the same block (the
              radial values of one harmonic of one atom; the list of plane waves). In a spin-polarized
              recording (SP=1 of record_mixer.sh) case.clmup and case.clmdn likewise.
  case.in1(c) as text.
  case.broyd* as numbers, record by record, relative to the largest number of the record; integers and
              flags must be equal.

With --stress the ways of the scheme that a well-behaved cycle does not take are compared: from the state of
a late recorded call, the new density (case.clmval) is replaced by a blend with the density of the first
iteration, in several strengths, and the mixer is called three times in a row with it, each time from the
state the original left. Residuals that rise make the scheme step back, reject the step or fall back to a
straight step. Three more series start a new history (no case.broyd*) from the late density
itself or a weak blend: the charge distance is then so small that the scheme starts in its restart mode and
leaves the files .BLim and .Restart for its second call; four calls in a row, the files included in the
comparison. Both programs run on the same files; ORIGINAL_MIXER is the copy of the original that is linked
with the BLAS of WIEN2k (WORKDIR_OF_COMPARE_MIXER/dump_mixer/SRC_mixer/mixer).
"""
import os, re, shutil, struct, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
new = os.environ.get("WIENX_BIN") or os.path.join(here, "..", "target", "release", "wienx")
num = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")

def value(t):
    return float(t.replace("D", "E").replace("d", "e"))

def last_digit(t):
    """The weight of the last digit of a printed number."""
    mantissa, _, exponent = t.upper().replace("D", "E").partition("E")
    decimals = len(mantissa.partition(".")[2])
    return 10.0 ** (int(exponent or 0) - decimals)

def scfm(theirs, ours):
    """(lines that differ beyond the three allowed kinds, number of lines with an allowed difference)."""
    note = "\n\n:VSNew: Total Rescaling   1.00000000"
    noted = theirs.count(note) != ours.count(note)
    if noted: theirs, ours = theirs.replace(note, ""), ours.replace(note, "")
    a, b = theirs.splitlines(), ours.splitlines()
    if len(a) != len(b): return [f"{len(a)} and {len(b)} lines"], 0
    bad, allowed = [], int(noted)
    table = set()
    for n, p in enumerate(a):
        if p.startswith("   #     SY Real"):
            m = n + 1
            while m < len(a) and re.match(r" +\d+ ", a[m]) and re.match(r" +\d+ ", b[m]): m += 1
            rows = [[value(t) for t in num.findall(l)] for l in a[n + 1:m]], [[value(t) for t in num.findall(l)] for l in b[n + 1:m]]
            if all(len(r) == 7 for side in rows for r in side):
                ok = True
                for c in range(1, 7):
                    x, y = [r[c] for r in rows[0]], [r[c] for r in rows[1]]
                    if c <= 2:  # SY: as pairs (real, imaginary), in any order
                        x = sorted((r[1], r[2]) for r in rows[0]); y = sorted((r[1], r[2]) for r in rows[1])
                        x, y = [v[c - 1] for v in x], [v[c - 1] for v in y]
                    top = max(map(abs, x + y)) or 1.0
                    if c <= 2: top = max(abs(r[k]) for side in rows for r in side for k in (1, 2)) or 1.0
                    # close pairs may sort differently; compare each value with the nearest of the other side
                    ok = ok and all(min(abs(u - v) for v in y) <= 1e-10 * top + 2e-5 * abs(u) for u in x)
                if ok:
                    changed = [k for k in range(n + 1, m) if a[k] != b[k]]
                    table.update(changed); allowed += len(changed)
    for n, (p, q) in enumerate(zip(a, b)):
        if p == q or n in table: continue
        if p.startswith(":DTRUS") and q.startswith(":DTRUS"):
            cut = lambda l: l.split("Increment")[0] + l.split("DMIX")[-1]
            p, q = cut(p), cut(q)
        x, y = num.findall(p), num.findall(q)
        if p.startswith(":SING") and q.startswith(":SING") and len(x) == len(y) == 3 and max(value(x[1]), value(y[1])) < 1e-20:
            allowed += 1; continue  # a direction that the filter removes: its numbers are rounding noise
        if len(x) != len(y) or (num.sub("#", p) != num.sub("#", q) and not p.startswith(":SING")):
            bad.append(f"line {n + 1}: {p!r} and {q!r}"); continue
        for u, v in zip(x, y):
            s, t = value(u), value(v)
            if p.startswith(":SING"): s, t = abs(s), abs(t)
            if abs(s - t) > 1.5 * max(last_digit(u), last_digit(v)):
                bad.append(f"line {n + 1}: {p!r} and {q!r}"); break
        else:
            allowed += 1
    return bad, allowed

# with the blank that stands where a positive number has no sign
exp = re.compile(r"[-+ ]?\d\.\d+E[-+]\d+")

def numbers(theirs, ours):
    """Largest difference of the real numbers of two texts, relative to the largest number of the same block
    (in case.clmsum: the radial values of one harmonic of one atom; the list of plane waves);
    None if the texts differ otherwise."""
    if theirs == ours: return 0.0
    a, b = theirs.splitlines(), ours.splitlines()
    if len(a) != len(b): return None
    worst, top, diff = 0.0, 0.0, 0.0
    for p, q in zip(a, b):
        x, y = exp.findall(p), exp.findall(q)
        if not x or len(x) != len(y):
            if exp.sub("#", p) != exp.sub("#", q): return None
            if top: worst = max(worst, diff / top)
            top, diff = 0.0, 0.0
            continue
        if p != q and exp.sub("#", p) != exp.sub("#", q): return None
        x, y = [float(u) for u in x], [float(v) for v in y]
        top = max(top, max(map(abs, x))); diff = max(diff, max(abs(s - t) for s, t in zip(x, y)))
    if top: worst = max(worst, diff / top)
    return worst

MIXED = {36: "<dii4sdd", 24: "<diiii", 12: "<di"}

def state(theirs, ours):
    """Largest relative difference of the reals of two state files; a text if they differ in another way."""
    if theirs == ours: return 0.0
    if len(theirs) != len(ours): return f"{len(theirs)} and {len(ours)} bytes"
    worst, at = 0.0, 0
    while at < len(theirs):
        n = struct.unpack_from("<i", theirs, at)[0]
        r, s = theirs[at + 4:at + 4 + n], ours[at + 4:at + 4 + n]; at += n + 8
        if r == s: continue
        if n in MIXED:
            for u, v in zip(struct.unpack(MIXED[n], r), struct.unpack(MIXED[n], s)):
                if isinstance(u, float):
                    if max(abs(u), abs(v)) > 0: worst = max(worst, abs(u - v) / max(abs(u), abs(v)))
                elif u != v: return f"a count or flag differs: {u} and {v}"
            continue
        if n % 8: return "a record of unknown layout differs"
        u, v = struct.unpack(f"<{n // 8}d", r), struct.unpack(f"<{n // 8}d", s)
        worst = max(worst, max(abs(p - q) for p, q in zip(u, v)) / max(max(map(abs, u)), 1e-300))
    return worst

def replay(recording, work):
    calls = sorted((int(d) for d in os.listdir(f"{recording}/rec") if d.isdigit()))
    rows, problems = [], []
    for n in calls:
        src = f"{recording}/rec/{n}"
        d = f"{work}/{os.path.basename(os.path.normpath(recording))}_{n}"
        shutil.rmtree(d, ignore_errors=True); shutil.copytree(f"{src}/in", d)
        case = next(f[:-7] for f in os.listdir(d) if f.endswith(".struct"))
        r = subprocess.run([new, "mixer", case], cwd=d, capture_output=True, text=True)
        if r.returncode:
            rows.append((n, "refused: " + (r.stderr.strip() or r.stdout.strip())[-150:])); continue
        row = {"identical": 0, "files": 0}
        for name in sorted(os.listdir(f"{src}/out")):
            theirs = open(f"{src}/out/{name}", "rb").read()
            if not os.path.exists(f"{d}/{name}"):
                problems.append(f"call {n}: {name} was not written"); continue
            ours = open(f"{d}/{name}", "rb").read()
            row["files"] += 1; row["identical"] += theirs == ours
            if name.endswith(".scfm"):
                bad, allowed = scfm(theirs.decode(), ours.decode())
                row["scfm"] = allowed
                problems += [f"call {n}: {name}: {b}" for b in bad[:5]]
            elif ".broyd" in name:
                v = state(theirs, ours)
                if isinstance(v, str): problems.append(f"call {n}: {name}: {v}")
                else: row["state"] = max(row.get("state", 0.0), v)
            elif name.endswith((".clmsum", ".clmup", ".clmdn")):
                v = numbers(theirs.decode(), ours.decode())
                if v is None: problems.append(f"call {n}: {name}: differs in more than numbers")
                else: row["density"] = max(row.get("density", 0.0), v)
            elif theirs != ours:
                problems.append(f"call {n}: {name} differs")
        extra = [f for f in os.listdir(d) if (".broyd" in f or f.startswith(".")) and not os.path.exists(f"{src}/out/{f}")]
        if extra: problems.append(f"call {n}: state files the original does not have: {extra}")
        mode = re.search(r":MIX  :  (\S+)", open(f"{d}/{case}.scfm").read())
        rows.append((n, row, mode.group(1) if mode else "?"))
        shutil.rmtree(d)
    return rows, problems

DEF = """ 5,'{c}.inm',       'old',    'formatted',-1
 6,'{c}.outputm',   'unknown','formatted',0
 7,'{c}.inc',       'old',    'formatted',-1
10,'{c}.clmsum_old','unknown','formatted',0
17,'{c}.clmval',    'unknown','formatted',-1
18,'{c}.clmsc',     'unknown','formatted',0
19,'{c}.clmcor',    'unknown','formatted',0
20,'{c}.struct',    'old',    'formatted',0
21,'{c}.scfm',      'unknown','formatted',0
22,'{c}.scf',       'unknown','formatted',0
31,'{c}.broyd1',    'unknown','unformatted',164896
32,'{c}.broyd2',    'unknown','unformatted',164896
51,'{c}.clmsum',    'unknown','formatted',0
"""
real = re.compile(r"[- ]\d\.\d{12}E[-+]\d\d")

def blend(a, b, weight):
    """The text a with every real number replaced by (1 - weight) * its value + weight * that of b."""
    out = []
    for p, q in zip(a.splitlines(), b.splitlines()):
        x, y = real.findall(p), real.findall(q)
        if len(x) != len(y) or not x: out.append(p); continue
        it = iter("%19.12E" % ((1 - weight) * float(u) + weight * float(v)) for u, v in zip(x, y))
        out.append(real.sub(lambda m: next(it), p))
    return "\n".join(out) + "\n"

def compare_dirs(theirs, ours, tag, problems):
    row = {"identical": 0, "files": 0}
    names = sorted(f for f in os.listdir(theirs) if f.rsplit(".", 1)[-1] in ("scfm", "clmsum", "in1", "in1c", "struct") or ".broyd" in f)
    for name in names:
        x = open(f"{theirs}/{name}", "rb").read()
        if not os.path.exists(f"{ours}/{name}"): problems.append(f"{tag}: {name} was not written"); continue
        y = open(f"{ours}/{name}", "rb").read()
        row["files"] += 1; row["identical"] += x == y
        if name.endswith(".scfm"):
            bad, allowed = scfm(x.decode(), y.decode()); row["scfm"] = allowed
            problems += [f"{tag}: {name}: {b}" for b in bad[:5]]
        elif ".broyd" in name:
            v = state(x, y)
            if isinstance(v, str): problems.append(f"{tag}: {name}: {v}")
            else: row["state"] = max(row.get("state", 0.0), v)
        elif name.endswith(".clmsum"):
            v = numbers(x.decode(), y.decode())
            if v is None: problems.append(f"{tag}: {name}: differs in more than numbers")
            else: row["density"] = v
        elif x != y: problems.append(f"{tag}: {name} differs")
    extra = [f for f in os.listdir(ours) if ".broyd" in f and f not in names]
    if extra: problems.append(f"{tag}: state files the original does not have: {extra}")
    return row

def stress(recording, work, original):
    calls = sorted(int(d) for d in os.listdir(f"{recording}/rec") if d.isdigit())
    if len(calls) < 5: return [], [f"{recording}: fewer than five calls"]
    n = calls[min(len(calls) - 1, 6)]
    src = f"{recording}/rec/{n}/in"
    case = next(f[:-7] for f in os.listdir(src) if f.endswith(".struct"))
    late = open(f"{src}/{case}.clmval").read()
    early = open(f"{recording}/rec/1/in/{case}.clmval").read()
    env = dict(os.environ, OMP_NUM_THREADS="1")
    rows, problems = [], []
    base = f"{work}/stress_{os.path.basename(os.path.normpath(recording))}"
    # The last three start a new history from a density that is close to the old one: the restart mode.
    series = [(w, False) for w in (1.0, 0.8, 0.65, 0.5, 0.4, 0.3, 0.1, 0.025, 0.006)] + [(w, True) for w in (0.0, 0.002, 0.01)]
    for weight, fresh in series:
        d = f"{base}_{weight}{'_new' if fresh else ''}"; shutil.rmtree(d, ignore_errors=True); shutil.copytree(src, f"{d}/in")
        open(f"{d}/in/{case}.clmval", "w").write(blend(late, early, weight))
        open(f"{d}/in/mixer.def", "w").write(DEF.format(c=case))
        for f in os.listdir(f"{d}/in"):
            if fresh and (".broyd" in f or f.startswith(".")): os.remove(f"{d}/in/{f}")
        for turn in (1, 2, 3, 4) if fresh else (1, 2, 3):
            tag = f"{'new, ' if fresh else ''}blend {weight}, call {turn}"
            for side in ("o", "w"): shutil.rmtree(f"{d}/{side}", ignore_errors=True); shutil.copytree(f"{d}/in", f"{d}/{side}")
            r = subprocess.run([original, "mixer.def"], cwd=f"{d}/o", env=env, capture_output=True, text=True)
            ended = "MIXER END" in r.stdout + r.stderr
            q = subprocess.run([new, "mixer", case], cwd=f"{d}/w", capture_output=True, text=True)
            dots = sorted(f for f in os.listdir(f"{d}/o") if f.startswith("."))
            if not ended or q.returncode:
                rows.append((tag, f"original {'ended' if ended else 'stopped'}{' leaving ' + ' '.join(dots) if dots else ''}; "
                                  f"wienx: {(q.stderr.strip() or 'ended')[-110:]}"))
                if ended and not q.returncode: problems.append(f"{tag}: only the original stopped")
                break
            text = open(f"{d}/o/{case}.scfm").read()
            flags = re.search(r":INFOF.*?((?: [TF]){3})\s*$", text, re.M)
            mode = re.search(r":MIX  :  (\S+)", text)
            rows.append((tag, compare_dirs(f"{d}/o", f"{d}/w", tag, problems), mode.group(1) if mode else "?",
                         flags.group(1).replace(" ", "") if flags else "---"))
            # The files that a restart from a converged density leaves for the next call (.BLim, .Restart).
            ours = sorted(f for f in os.listdir(f"{d}/w") if f.startswith("."))
            if dots != ours or any(open(f"{d}/o/{f}", "rb").read() != open(f"{d}/w/{f}", "rb").read() for f in dots):
                problems.append(f"{tag}: the original left {dots}, wienx {ours}, or their contents differ")
            if dots: rows.append((tag, "both left " + " ".join(dots)))
            for f in os.listdir(f"{d}/in"):
                if f.startswith("."): os.remove(f"{d}/in/{f}")
            for f in dots: shutil.copy(f"{d}/o/{f}", f"{d}/in/{f}")
            # The next call starts from what the original left.
            for f in os.listdir(f"{d}/o"):
                if ".broyd" in f or f.endswith((".in1", ".in1c", ".struct")): shutil.copy(f"{d}/o/{f}", f"{d}/in/{f}")
            for f in os.listdir(f"{d}/in"):
                if ".broyd" in f and not os.path.exists(f"{d}/o/{f}"): os.remove(f"{d}/in/{f}")
            shutil.copy(f"{d}/o/{case}.clmsum", f"{d}/in/{case}.clmsum_old")
        shutil.rmtree(d)
    return rows, problems

def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--stress":
        if len(sys.argv) < 5: sys.exit(__doc__)
        original, work = os.path.abspath(sys.argv[2]), sys.argv[3]; os.makedirs(work, exist_ok=True)
        failed = False
        for recording in sys.argv[4:]:
            rows, problems = stress(recording, work, original)
            print(f"{recording}: stress")
            print("  blend and call        scheme  stiffer/reject/back  files identical  scfm lines allowed   density      state")
            for row in rows:
                if isinstance(row[1], str): print(f"  {row[0]:20s}  {row[1]}"); continue
                tag, r, mode, flags = row
                print(f"  {tag:20s}  {mode:6s}  {flags:19s}  {r['identical']:5d} of {r['files']:<2d}      {r.get('scfm', 0):6d}"
                      f"            {r.get('density', 0.0):9.1e}  {r.get('state', 0.0):9.1e}")
            for p in problems: print("  PROBLEM", p)
            print(f"  {len(problems)} problems")
            failed = failed or bool(problems)
        sys.exit(1 if failed else 0)
    if len(sys.argv) < 3: sys.exit(__doc__)
    work = sys.argv[1]; os.makedirs(work, exist_ok=True)
    failed = False
    for recording in sys.argv[2:]:
        rows, problems = replay(recording, work)
        print(f"{recording}: {len(rows)} calls")
        print("  call  scheme  files identical   scfm lines within allowed differences   density      state")
        done = 0
        for row in rows:
            if isinstance(row[1], str):
                print(f"  {row[0]:4d}  {row[1]}"); continue
            n, r, mode = row; done += 1
            print(f"  {n:4d}  {mode:6s}  {r['identical']:5d} of {r['files']:<2d}       {r.get('scfm', 0):6d}"
                  f"                                  {r.get('density', 0.0):9.1e}  {r.get('state', 0.0):9.1e}")
        for p in problems: print("  PROBLEM", p)
        refused = len(rows) - done
        print(f"  {done} calls replayed, {refused} refused, {len(problems)} problems")
        failed = failed or bool(problems)
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
