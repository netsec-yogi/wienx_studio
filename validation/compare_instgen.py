#!/usr/bin/env python3
"""Compare `wienx instgen` with instgen_lapw of WIEN2k: compare_instgen.py WORKDIR

Every element of the script's tables is put into struct files (the script reads only the first two characters of
the lines with RMT=), alone and in random groups, and case.inst is written by both programs with -up, -dn, -nm and
with -ask and random answers (the script is given the answers on its standard input, `wienx instgen` as letters).
The files must be identical byte for byte. Seaborgium is compared apart: the script misspells four of its lines
in each of its three tables (defect D-25), so the files must differ there, and only in the lines of 6d.
"""
import os, random, re, shutil, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
ref = f"{root}/.reference/wienroot"
new = os.environ.get("WIENX_BIN") or f"{root}/target/release/wienx"
work = sys.argv[1]
script = open(f"{ref}/instgen_lapw").read()
elements = list(dict.fromkeys(re.findall(r"^\s*case\s+(\w+):\s*$", script.split("\nspup:")[1].split("\nspdn:")[0], re.M)))
assert len(elements) == 119, len(elements)
random.seed(20261225)

def struct(symbols):
    lines = ["generated", "P   LATTICE,NONEQUIV.ATOMS:%3d" % len(symbols)]
    for n, s in enumerate(symbols):
        lines.append("ATOM%4d: X=0.00000000 Y=0.00000000 Z=0.00000000" % -(n + 1))
        lines.append("%-10s NPT=  781  R0=0.00010000 RMT=    2.0000   Z:%5.1f" % (s + str(n % 9 + 1) if len(s) == 2 else s, 1.0))
    return "\n".join(lines) + "\n"

def both(name, symbols, option, answers=None):
    """The two files for these atoms and this option."""
    out = []
    for who in ("original", "wienx"):
        d = f"{work}/{who}/{name}"
        shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        open(f"{d}/{name}.struct", "w").write(struct(symbols))
        if who == "original":
            env = dict(os.environ, WIENROOT=ref, PATH=ref + ":" + os.environ["PATH"])
            args = ["instgen_lapw", "-s"] + ([option] if option else [])
            # an answer that is no letter of the three is asked for again
            text = "".join(a + "\n" for a in answers) if answers else ""
            subprocess.run(args, cwd=d, env=env, input=text, capture_output=True, text=True)
        else:
            args = [new, "instgen", name] + ([option] if option else []) + (["".join(answers)] if answers else [])
            r = subprocess.run(args, cwd=d, capture_output=True, text=True)
            assert r.returncode == 0, (args, r.stderr)
        out.append(open(f"{d}/{name}.inst").read())
    return out

groups = [[e] for e in elements if e != "Sg"]
plain = [e for e in elements if e != "Sg"]
for n in range(40):
    groups.append(random.sample(plain, random.randint(2, 9)))
count = different = 0
for n, symbols in enumerate(groups):
    for option in (None, "-up", "-dn", "-nm", "-ask"):
        answers = [random.choice("udn") for _ in symbols] if option == "-ask" else None
        a, b = both(f"c{n}", symbols, option, answers)
        count += 1
        if a != b:
            different += 1
            print(f"  different: {symbols} {option} {answers}")
print(f"instgen: {count - different} of {count} files identical to instgen_lapw "
      f"({len(plain)} elements alone and {len(groups) - len(plain)} groups, each with the default, -up, -dn, -nm and -ask)")
# seaborgium: the lines of 6d are missing in the file of the script
bad = 0
for option, answers in ((None, None), ("-dn", None), ("-nm", None), ("-ask", ["d"])):
    a, b = both("sg", ["Sg"], option, answers)
    rest = [l for l in b.splitlines() if not l.startswith("6, 2") and not l.startswith("6,-3")]
    if a.splitlines() != rest or len(b.splitlines()) != len(rest) + 4:
        bad += 1
        print(f"  seaborgium {option}: not the difference of defect D-25")
print(f"seaborgium: {4 - bad} of 4 files differ from the script's by the four lines it misspells (defect D-25), and by nothing else")
sys.exit(1 if different or bad else 0)
