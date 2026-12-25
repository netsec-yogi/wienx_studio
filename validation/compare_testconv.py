#!/usr/bin/env python3
"""Compare `wienx testconv` with testconv of WIEN2k on records of SCF runs.

usage: compare_testconv.py WORKDIR FILE.scf [FILE.scf ...]

Every record is cut after each of its iterations, and both programs test the energy and the charge distance of
each piece with several limits. The words they print (flag, limit, difference, last value) must be equal.
"""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
WIENX = os.path.join(HERE, "..", "target", "release", "wienx")
ORIGINAL = os.path.join(HERE, "..", ".reference", "wienroot", "testconv_lapw")
LIMITS = {":ENE": ["0.0001", "0.000001", "0.00000001", "0.1", "0", ".00001"],
          ":DIS": ["0.00001", "0.0001", "0.0000", "0.005", "1", ".0000223"]}

def pieces(text):
    """The record up to the end of each iteration (the :ENE line of mixer is its last but few lines)."""
    lines = text.splitlines(keepends=True)
    ends = [i for i, l in enumerate(lines) if l.startswith(":ITE")][1:] + [len(lines)]
    return ["".join(lines[:e]) for e in ends]

def main():
    work, files = sys.argv[1], sys.argv[2:]
    os.makedirs(work, exist_ok=True)
    count, bad = 0, []
    for path in files:
        text = open(path, errors="replace").read()
        for n, piece in enumerate(pieces(text), 1):
            open(os.path.join(work, "t.scf"), "w").write(piece)
            for label, limits in LIMITS.items():
                for limit in limits:
                    args = ["-p", label, "-c", limit]
                    a = subprocess.run([ORIGINAL, *args, "-f", "t"], cwd=work, capture_output=True, text=True)
                    b = subprocess.run([WIENX, "testconv", "t", *args], cwd=work, capture_output=True, text=True)
                    count += 1
                    if a.stdout.split() != b.stdout.split() or b.returncode:
                        bad.append(f"{path} iteration {n} {label} {limit}: {a.stdout.split()} / {b.stdout.split()} {b.stderr.strip()}")
    print(f"testconv: {count - len(bad)} of {count} tests print the same words as the original ({len(files)} records)")
    for line in bad[:20]: print("  DIFFERENT", line)
    sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
