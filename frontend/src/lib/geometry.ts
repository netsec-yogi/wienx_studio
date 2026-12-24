// Presentation geometry only: placing already-validated fractional coordinates
// on screen. Nothing here feeds back into a structure; every edit, conversion
// and check of a structure is done by the backend.

import type { Mat3, Site, Vec3 } from "../types/api";

export interface DisplayAtom {
  /** Index into Structure.sites. */
  site: number;
  /** Which replicated cell the atom is drawn in. */
  image: Vec3;
  /** Fractional coordinates including the image offset. */
  fractional: Vec3;
  /** Cartesian position in ångström. */
  position: Vec3;
}

export interface DisplayBond {
  from: number;
  to: number;
}

export type Segment = [Vec3, Vec3];

/** cartesian = fractional · lattice.vectors (rows a, b, c). */
export function fractionalToCartesian(fractional: Vec3, vectors: Mat3): Vec3 {
  const [a, b, c] = vectors;
  const [u, v, w] = fractional;
  return [
    u * a[0] + v * b[0] + w * c[0],
    u * a[1] + v * b[1] + w * c[1],
    u * a[2] + v * b[2] + w * c[2],
  ];
}

export function clampReplication(value: number): number {
  if (!Number.isFinite(value)) return 1;
  return Math.min(3, Math.max(1, Math.round(value)));
}

/** Copies of every site in each of the `repeat` cells along a, b and c. */
export function replicateSites(sites: readonly Site[], vectors: Mat3, repeat: Vec3): DisplayAtom[] {
  const [na, nb, nc] = [clampReplication(repeat[0]), clampReplication(repeat[1]), clampReplication(repeat[2])];
  const atoms: DisplayAtom[] = [];
  for (let i = 0; i < na; i += 1) {
    for (let j = 0; j < nb; j += 1) {
      for (let k = 0; k < nc; k += 1) {
        sites.forEach((site, index) => {
          const fractional: Vec3 = [site.fractional[0] + i, site.fractional[1] + j, site.fractional[2] + k];
          atoms.push({ site: index, image: [i, j, k], fractional, position: fractionalToCartesian(fractional, vectors) });
        });
      }
    }
  }
  return atoms;
}

/** The twelve edges of the cell whose origin corner is at fractional `origin`. */
export function cellEdges(vectors: Mat3, origin: Vec3 = [0, 0, 0]): Segment[] {
  const corner = (i: number, j: number, k: number): Vec3 =>
    fractionalToCartesian([origin[0] + i, origin[1] + j, origin[2] + k], vectors);
  const edges: Segment[] = [];
  for (const p of [0, 1]) {
    for (const q of [0, 1]) {
      edges.push([corner(0, p, q), corner(1, p, q)]);
      edges.push([corner(p, 0, q), corner(p, 1, q)]);
      edges.push([corner(p, q, 0), corner(p, q, 1)]);
    }
  }
  return edges;
}

/** Lattice lines of a block of `repeat` cells (each line drawn once). */
export function latticeGrid(vectors: Mat3, repeat: Vec3): Segment[] {
  const [na, nb, nc] = [clampReplication(repeat[0]), clampReplication(repeat[1]), clampReplication(repeat[2])];
  const at = (i: number, j: number, k: number): Vec3 => fractionalToCartesian([i, j, k], vectors);
  const lines: Segment[] = [];
  for (let j = 0; j <= nb; j += 1) for (let k = 0; k <= nc; k += 1) lines.push([at(0, j, k), at(na, j, k)]);
  for (let i = 0; i <= na; i += 1) for (let k = 0; k <= nc; k += 1) lines.push([at(i, 0, k), at(i, nb, k)]);
  for (let i = 0; i <= na; i += 1) for (let j = 0; j <= nb; j += 1) lines.push([at(i, j, 0), at(i, j, nc)]);
  return lines;
}

export function distance(p: Vec3, q: Vec3): number {
  return Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
}

export const BOND_TOLERANCE = 1.15;
/** Above this many drawn atoms the pair search is skipped to keep the view responsive. */
export const BOND_ATOM_LIMIT = 1500;
/** Pairs closer than this are overlapping sites, not bonds. */
const MIN_BOND_LENGTH = 0.4;

/**
 * DISPLAY ONLY. Draws a stick between two drawn atoms when their distance is
 * below (r1 + r2) × 1.15 with r the covalent radius. This is a drawing
 * heuristic, not a statement about chemical bonding, and it only considers the
 * atoms on screen (no periodic images beyond the replicated cells).
 */
export function displayBonds(atoms: readonly DisplayAtom[], radii: readonly (number | null)[]): DisplayBond[] {
  if (atoms.length > BOND_ATOM_LIMIT) return [];
  const bonds: DisplayBond[] = [];
  for (let i = 0; i < atoms.length; i += 1) {
    const first = atoms[i];
    const r1 = first === undefined ? null : radii[first.site];
    if (first === undefined || r1 === null || r1 === undefined) continue;
    for (let j = i + 1; j < atoms.length; j += 1) {
      const second = atoms[j];
      const r2 = second === undefined ? null : radii[second.site];
      if (second === undefined || r2 === null || r2 === undefined) continue;
      const d = distance(first.position, second.position);
      if (d >= MIN_BOND_LENGTH && d <= (r1 + r2) * BOND_TOLERANCE) bonds.push({ from: i, to: j });
    }
  }
  return bonds;
}

/** Centre and radius of a sphere enclosing the drawn block of cells (for camera framing). */
export function boundingSphere(vectors: Mat3, repeat: Vec3): { center: Vec3; radius: number } {
  const [na, nb, nc] = [clampReplication(repeat[0]), clampReplication(repeat[1]), clampReplication(repeat[2])];
  const center = fractionalToCartesian([na / 2, nb / 2, nc / 2], vectors);
  let radius = 0;
  for (const i of [0, na]) {
    for (const j of [0, nb]) {
      for (const k of [0, nc]) radius = Math.max(radius, distance(center, fractionalToCartesian([i, j, k], vectors)));
    }
  }
  return { center, radius };
}
