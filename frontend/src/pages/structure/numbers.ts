import { parseNumber } from "../../lib/format";
import type { Vec3 } from "../../types/api";

/** Parses three typed numbers; null when any of them is not a number. */
export function parseTriple(texts: readonly [string, string, string]): Vec3 | null {
  const values = texts.map(parseNumber);
  const [x, y, z] = values;
  if (x === null || y === null || z === null || x === undefined || y === undefined || z === undefined) return null;
  return [x, y, z];
}

export type Triple = [string, string, string];

export function withEntry(triple: Triple, index: number, value: string): Triple {
  const next: Triple = [...triple];
  next[index] = value;
  return next;
}
