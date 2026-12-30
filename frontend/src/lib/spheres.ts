import type { CalculationSettings, SphereAtom, SpheresPreview } from "../types/api";

/** The answer of the engine to one question about the spheres, with what it was asked for. */
export interface Asked {
  key: string;
  result: SpheresPreview | null;
  error: string | null;
}

/** The choices of the section "RMT / X nn Parameters" of a new calculation. */
export interface SpheresChoice {
  /** Radii are given by hand. */
  manual: boolean;
  /** A radius typed for one atom goes to all atoms of its element. */
  same: boolean;
  /** The radius typed for each inequivalent atom, by its number. */
  rows: Record<number, string>;
  /** The structure the rows were typed for: number and element of its atoms. */
  rowsFor: string | null;
  /** nn is run with a factor of the user's. */
  nn: boolean;
  factor: string;
  /** The atoms of the structure with their automatic radii. */
  listed: Asked | null;
  /** The last run of nn. */
  check: Asked | null;
  /** The key of the check whose radii were accepted. */
  accepted: string | null;
  /** Radii typed for other atoms were dropped because the structure changed. */
  dropped: boolean;
}

export const NO_SPHERES: SpheresChoice = { manual: false, same: true, rows: {}, rowsFor: null, nn: false, factor: "2", listed: null, check: null, accepted: null, dropped: false };

export const RADIUS_RANGE = [0.3, 5] as const;
export const FACTOR_RANGE = [1, 10] as const;
/** The precisions 2 and 3 of the initialisation take no larger sphere. */
export const LARGEST_AT_HIGH_PRECISION = 2.35;

const DECIMAL = /^(\d+\.?\d*|\.\d+)$/;

/** What is wrong with a radius as typed, as the backend checks it. */
export function radiusError(text: string, precision: number): string | null {
  const value = text.trim();
  if (value === "") return "A radius is needed.";
  if (!DECIMAL.test(value) || value.length > 12) return "Not a number.";
  const radius = Number(value);
  if (!(radius >= RADIUS_RANGE[0] && radius <= RADIUS_RANGE[1])) return `Must be between ${RADIUS_RANGE[0]} and ${RADIUS_RANGE[1]} bohr.`;
  if (precision >= 2 && radius > LARGEST_AT_HIGH_PRECISION) return `The precisions 2 and 3 take at most ${LARGEST_AT_HIGH_PRECISION} bohr.`;
  return null;
}

export function factorError(text: string): string | null {
  const value = text.trim();
  if (value === "") return "The factor is needed.";
  if (!DECIMAL.test(value) || value.length > 12 || !(Number(value) >= FACTOR_RANGE[0] && Number(value) <= FACTOR_RANGE[1])) return `The factor must be a number from ${FACTOR_RANGE[0]} to ${FACTOR_RANGE[1]}.`;
  return null;
}

/** Number and element of the atoms: radii typed belong to exactly these. */
export function atomsKey(atoms: SphereAtom[]): string {
  return atoms.map((atom) => `${atom.atom}:${atom.element}`).join(",");
}

/** The radii as a calculation takes them, as text: what the rows start with. */
export function rowsOf(atoms: SphereAtom[], which: "rmt" | "estimate"): Record<number, string> {
  return Object.fromEntries(atoms.map((atom) => [atom.atom, String(which === "estimate" ? (atom.estimate ?? atom.rmt) : atom.rmt)]));
}

/** What a check of the spheres depends on besides the structure. */
export function checkKey(structureKey: string, choice: SpheresChoice): string {
  const rows = choice.manual
    ? Object.entries(choice.rows)
        .map(([atom, text]) => `${atom}=${text.trim()}`)
        .join(",")
    : null;
  return JSON.stringify([structureKey, rows, choice.nn ? choice.factor.trim() : "2"]);
}

/** The settings of a calculation for these choices; the fields are known to be valid. */
export function spheresSettings(choice: SpheresChoice): Pick<CalculationSettings, "radii" | "nn_factor"> {
  const settings: Pick<CalculationSettings, "radii" | "nn_factor"> = {};
  const atoms = choice.listed?.result?.atoms;
  if (choice.manual && atoms !== undefined) {
    settings.radii = atoms.map((atom) => ({ atom: atom.atom, element: atom.element, radius: (choice.rows[atom.atom] ?? "").trim() }));
  }
  if (choice.nn) settings.nn_factor = choice.factor.trim();
  return settings;
}

export type RowStatus = "valid" | "warning" | "invalid" | "unchecked";

/** The status of one row: what is wrong with the number typed, else what nn found for it, if nn was run for these radii. */
export function rowStatus(atom: SphereAtom, text: string, precision: number, checked: SphereAtom | undefined): { status: RowStatus; messages: string[] } {
  const error = radiusError(text, precision);
  if (error !== null) return { status: "invalid", messages: [error] };
  const messages: string[] = [];
  if (atom.estimate !== null && Number(text) < 0.8 * atom.estimate) messages.push(`Much smaller than the ${atom.estimate.toFixed(2)} bohr that setrmt would choose: more plane waves are needed for the same accuracy.`);
  if (checked === undefined) return { status: messages.length > 0 ? "warning" : "unchecked", messages };
  if (checked.status === "invalid") return { status: "invalid", messages: checked.messages };
  return { status: messages.length > 0 || checked.status === "warning" ? "warning" : "valid", messages };
}

/** The value that follows an option of the engine, if the option is there. */
export function optionOf(options: string[], name: string): string | null {
  const at = options.indexOf(name);
  return at < 0 ? null : (options[at + 1] ?? null);
}

/** The radii given by hand for a calculation, from the options of its initialisation ("-rmt 1:Si:2.10,2:O:1.60"), in words. */
export function describeRadii(options: string[]): string | null {
  const list = optionOf(options, "-rmt");
  if (list === null) return null;
  return list
    .split(",")
    .map((item) => {
      const [atom, element, radius] = item.split(":");
      return `atom ${atom ?? "?"} (${element ?? "?"}) ${radius ?? "?"} bohr`;
    })
    .join(", ");
}

/** Why a calculation cannot start with these choices yet, if it cannot. */
export function spheresError(choice: SpheresChoice, structureKey: string, precision: number, reduction: string): string | null {
  if (!choice.manual && !choice.nn) return null;
  if (choice.nn && factorError(choice.factor) !== null) return "The factor of X nn is not valid.";
  if (choice.manual) {
    if (reduction.trim() !== "") return "Radii given by hand and a reduction of the sphere radii do not go together: the reduction sets all radii anew.";
    const atoms = choice.listed?.key === structureKey ? choice.listed.result?.atoms : undefined;
    if (atoms === undefined) return "The atoms of the structure are not listed yet: the radii cannot be given.";
    if (choice.rowsFor !== atomsKey(atoms)) return "The radii were typed for other atoms than those of this structure.";
    const wrong = atoms.find((atom) => radiusError(choice.rows[atom.atom] ?? "", precision) !== null);
    if (wrong !== undefined) return `The radius of atom ${wrong.atom} (${wrong.name}) is not valid.`;
  }
  const key = checkKey(structureKey, choice);
  if (choice.check?.key !== key || choice.check.result === null) return "Run X nn for these radii first: the spheres are checked before the calculation starts.";
  if (!choice.check.result.valid) return "Spheres overlap: change the radii and run X nn again.";
  if (choice.accepted !== key) return "Accept the radii that X nn found valid to go on.";
  return null;
}
