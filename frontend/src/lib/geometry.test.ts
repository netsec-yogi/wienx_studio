import { describe, expect, it } from "vitest";
import type { Mat3, Site } from "../types/api";
import {
  BOND_ATOM_LIMIT,
  boundingSphere,
  cellEdges,
  clampReplication,
  displayBonds,
  fractionalToCartesian,
  latticeGrid,
  replicateSites,
  type DisplayAtom,
} from "./geometry";

const CUBIC: Mat3 = [[4, 0, 0], [0, 4, 0], [0, 0, 4]];
// Hexagonal cell, a = 3, c = 5: rows are the lattice vectors.
const HEX: Mat3 = [[3, 0, 0], [-1.5, 2.598076211353316, 0], [0, 0, 5]];

function site(element: string, fractional: [number, number, number]): Site {
  return { label: element, element, fractional };
}

describe("fractionalToCartesian", () => {
  it("multiplies the fractional row vector with the lattice rows", () => {
    expect(fractionalToCartesian([0.5, 0.25, 0.75], CUBIC)).toEqual([2, 1, 3]);
    const [x, y, z] = fractionalToCartesian([1 / 3, 2 / 3, 0.5], HEX);
    expect(x).toBeCloseTo(0, 12);
    expect(y).toBeCloseTo(1.7320508075688772, 12);
    expect(z).toBeCloseTo(2.5, 12);
  });

  it("maps the unit fractional vectors to the lattice vectors", () => {
    expect(fractionalToCartesian([0, 1, 0], HEX)).toEqual([...HEX[1]]);
  });
});

describe("replicateSites", () => {
  const sites = [site("Na", [0, 0, 0]), site("Cl", [0.5, 0.5, 0.5])];

  it("returns one atom per site for a single cell", () => {
    const atoms = replicateSites(sites, CUBIC, [1, 1, 1]);
    expect(atoms).toHaveLength(2);
    expect(atoms[1]).toEqual({ site: 1, image: [0, 0, 0], fractional: [0.5, 0.5, 0.5], position: [2, 2, 2] });
  });

  it("offsets the copies by whole lattice vectors", () => {
    const atoms = replicateSites(sites, CUBIC, [2, 1, 3]);
    expect(atoms).toHaveLength(2 * 2 * 1 * 3);
    const copy = atoms.find((atom) => atom.site === 1 && atom.image[0] === 1 && atom.image[2] === 2);
    expect(copy?.position).toEqual([6, 2, 10]);
    expect(new Set(atoms.map((atom) => atom.position.join(","))).size).toBe(atoms.length);
  });

  it("clamps the replication to 1–3 cells", () => {
    expect(clampReplication(0)).toBe(1);
    expect(clampReplication(7)).toBe(3);
    expect(clampReplication(Number.NaN)).toBe(1);
    expect(replicateSites(sites, CUBIC, [9, 0, 1])).toHaveLength(2 * 3);
  });
});

describe("cell drawing helpers", () => {
  it("gives the twelve edges of a cell, each as long as a lattice vector", () => {
    const edges = cellEdges(HEX);
    expect(edges).toHaveLength(12);
    const lengths = edges.map(([p, q]) => Math.hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2])).sort((x, y) => x - y);
    expect(lengths.slice(0, 8).every((length) => Math.abs(length - 3) < 1e-12)).toBe(true);
    expect(lengths.slice(8).every((length) => Math.abs(length - 5) < 1e-12)).toBe(true);
  });

  it("draws every lattice line of a replicated block once", () => {
    expect(latticeGrid(CUBIC, [1, 1, 1])).toHaveLength(12);
    expect(latticeGrid(CUBIC, [2, 2, 2])).toHaveLength(27);
  });

  it("encloses the replicated block", () => {
    const { center, radius } = boundingSphere(CUBIC, [2, 1, 1]);
    expect(center).toEqual([4, 2, 2]);
    expect(radius).toBeCloseTo(Math.hypot(4, 2, 2), 12);
  });
});

describe("displayBonds (display heuristic)", () => {
  const atoms: DisplayAtom[] = replicateSites([site("C", [0, 0, 0]), site("C", [0.4, 0, 0]), site("X", [0.2, 0, 0])], CUBIC, [1, 1, 1]);

  it("connects atoms closer than 1.15 × the sum of covalent radii", () => {
    // C–C distance 1.6 Å; radii 0.76 Å → threshold 1.748 Å.
    expect(displayBonds(atoms, [0.76, 0.76, null])).toEqual([{ from: 0, to: 1 }]);
    // radii 0.6 Å → threshold 1.38 Å: no stick.
    expect(displayBonds(atoms, [0.6, 0.6, null])).toEqual([]);
  });

  it("draws nothing for elements without a covalent radius or for coincident atoms", () => {
    expect(displayBonds(atoms, [null, null, null])).toEqual([]);
    const coincident = replicateSites([site("C", [0, 0, 0]), site("C", [0, 0, 0])], CUBIC, [1, 1, 1]);
    expect(displayBonds(coincident, [0.76, 0.76])).toEqual([]);
  });

  it("skips the search above the atom limit", () => {
    const many = Array.from({ length: BOND_ATOM_LIMIT + 1 }, (_, index): DisplayAtom => ({ site: 0, image: [0, 0, 0], fractional: [0, 0, 0], position: [index * 0.5, 0, 0] }));
    expect(displayBonds(many, [0.76])).toEqual([]);
  });
});
