#!/usr/bin/env python3
"""Compare two dumps of the Coulomb potential number by number. usage: compare_dump.py REFERENCE OURS

Exit status 0 if every number is identical; otherwise prints the largest deviation per section.
"""
import math, sys


def tokens(path):
    out = []
    for line in open(path):
        for t in line.split():
            try:
                out.append(float(t))
            except ValueError:
                out.append(t)
    return out


def main():
    a, b = tokens(sys.argv[1]), tokens(sys.argv[2])
    if len(a) != len(b):
        print(f"different length: {len(a)} and {len(b)} tokens")
        return 1
    section, worst, bad = "", {}, 0
    for x, y in zip(a, b):
        if isinstance(x, str) or isinstance(y, str):
            if x != y:
                print(f"layout differs: {x!r} and {y!r}")
                return 1
            section = x
        elif x != y or math.copysign(1, x) != math.copysign(1, y):   # also the sign of zero
            bad += 1
            d = abs(x - y)
            rel = d / max(abs(x), abs(y)) if d else 0.0
            w = worst.get(section, (0.0, 0.0))
            worst[section] = (max(w[0], d), max(w[1], rel))
    for s, (d, rel) in worst.items():
        print(f"{s}: largest difference {d:.3e} absolute, {rel:.3e} relative")
    n = sum(isinstance(x, float) for x in a)
    print(f"{n - bad} of {n} numbers identical")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
