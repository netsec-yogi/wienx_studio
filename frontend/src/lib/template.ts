import type { CalculationSettings } from "../types/api";
import { NO_OPTICS, type HubbardRow, type OpticsChoice } from "./jobs";
import { NO_SPHERES, type SpheresChoice } from "./spheres";

/** A calculation to start another one alike from: its settings as they were given, and the structure it started with. */
export interface CalculationTemplate {
  /** Name of the calculation the settings are from. */
  name: string;
  projectId: string;
  /** Whether it started from the structure of its project (true) or from a struct file. */
  fromStructure: boolean;
  /** The struct file it was given, if it started from one. */
  file: { name: string; size: number; text: string } | null;
  settings: CalculationSettings;
}

type Triple = [string, string, string];
export type SymmetryChoice = "find" | "find4" | "find3" | "given";
export type KindChoice = "scf" | "positions" | "volume" | "volume_positions" | "shape" | "shape_positions" | "volume_shape" | "volume_shape_positions" | "phonons";

/** What every field of the dialog for a new calculation starts with. */
export interface Fields {
  symmetry: SymmetryChoice | null;
  radii: "file" | "set";
  precision: "0" | "1" | "2" | "3";
  functional: "PBE" | "PBESOL" | "LDA";
  spin: "no" | "yes";
  moments: string;
  fixedMoment: string;
  spinOperation: string;
  hubbard: "no" | "yes";
  doubleCounting: "fll" | "amf" | "hmf";
  shells: HubbardRow[];
  bands: "no" | "yes";
  bandPath: string;
  bandAtom: string;
  bandPart: "total" | "s" | "p" | "d" | "f";
  dos: "no" | "yes";
  dosKpoints: string;
  optics: OpticsChoice;
  kpoints: string;
  divisions: Triple;
  kshift: "shifted" | "centre";
  rkmax: string;
  broadening: string;
  energyLimit: string;
  chargeLimit: string;
  iterations: string;
  kind: KindChoice;
  method: "bfgs" | "lbfgs" | "cg";
  forceLimit: string;
  geometries: string;
  largestStep: string;
  fixedAtoms: string;
  layerLow: string;
  layerHigh: string;
  volumeRange: string;
  volumePoints: string;
  eosOrder: "3" | "2";
  refinements: string;
  volumeTolerance: string;
  shapeRange: string;
  shapeRatio: "c/a" | "b/a";
  shapePoints: string;
  shapeTolerance: string;
  reduction: string;
  spheres: SpheresChoice;
  supercell: Triple;
  displacement: string;
  qMesh: Triple;
  highestTemperature: string;
  cellsAtOnce: string;
  born: "no" | "yes";
  bornMesh: Triple;
  dielectric: string;
  dielectricFrom: "given" | "calculated";
  dielectricPoints: string;
  dielectricAbove: string;
  raman: "no" | "yes";
  ramanPoints: string;
  ramanAbove: string;
  ramanFiner: string;
}

/** The dialog as it opens for a calculation from nothing. */
export const BLANK: Fields = {
  symmetry: null,
  radii: "file",
  precision: "1",
  functional: "PBE",
  spin: "no",
  moments: "",
  fixedMoment: "",
  spinOperation: "",
  hubbard: "no",
  doubleCounting: "fll",
  shells: [{ atom: "", shell: "d", u: "", j: "" }],
  bands: "no",
  bandPath: "",
  bandAtom: "",
  bandPart: "total",
  dos: "no",
  dosKpoints: "",
  optics: NO_OPTICS,
  kpoints: "",
  divisions: ["", "", ""],
  kshift: "shifted",
  rkmax: "",
  broadening: "",
  energyLimit: "0.0001",
  chargeLimit: "",
  iterations: "40",
  kind: "scf",
  method: "bfgs",
  forceLimit: "0.05",
  geometries: "40",
  largestStep: "0.2",
  fixedAtoms: "",
  layerLow: "",
  layerHigh: "",
  volumeRange: "10",
  volumePoints: "5",
  eosOrder: "3",
  refinements: "1",
  volumeTolerance: "0.1",
  shapeRange: "4",
  shapeRatio: "c/a",
  shapePoints: "5",
  shapeTolerance: "0.1",
  reduction: "",
  spheres: NO_SPHERES,
  supercell: ["2", "2", "2"],
  displacement: "0.01",
  qMesh: ["16", "16", "16"],
  highestTemperature: "1000",
  cellsAtOnce: "1",
  born: "no",
  bornMesh: ["", "", ""],
  dielectric: "",
  dielectricFrom: "given",
  dielectricPoints: "",
  dielectricAbove: "4",
  raman: "no",
  ramanPoints: "",
  ramanAbove: "4",
  ramanFiner: "",
};

const text = (value: number | string | undefined, otherwise = ""): string => (value === undefined ? otherwise : String(value));
const triple = (values: readonly number[] | undefined, otherwise: Triple): Triple => (values?.length === 3 ? [String(values[0]), String(values[1]), String(values[2])] : otherwise);
const yes = (wanted: boolean | undefined): "no" | "yes" => (wanted === true ? "yes" : "no");

/**
 * The fields of the dialog filled from the settings of a calculation, so that sending the dialog unchanged asks for
 * the same settings again. What a setting does not name is left empty (the engine chooses), not set to the
 * proposal of a blank dialog; parts that are not asked for at all (no phonons, no volumes) keep their proposals.
 */
export function fieldsOf(settings: CalculationSettings): Fields {
  const s = settings;
  const positions = s.position_optimization;
  const volumes = s.volume_optimization;
  const phonons = s.phonons;
  const shape = s.shape_optimization;
  const born = phonons?.born_charges;
  const kind: KindChoice = phonons !== undefined ? "phonons" : shape !== undefined && volumes !== undefined ? (positions !== undefined ? "volume_shape_positions" : "volume_shape") : shape !== undefined ? (positions !== undefined ? "shape_positions" : "shape") : volumes !== undefined ? (positions !== undefined ? "volume_positions" : "volume") : positions !== undefined ? "positions" : "scf";
  const symmetry: SymmetryChoice | null =
    s.find_symmetry === undefined ? null : !s.find_symmetry ? "given" : s.symmetry_tolerance === "0.0002" ? "find4" : s.symmetry_tolerance === "0.002" ? "find3" : "find";
  const spheres: SpheresChoice = {
    ...NO_SPHERES,
    manual: s.radii !== undefined && s.radii.length > 0,
    // typed atom by atom before: nothing is spread over an element on its own now
    same: s.radii === undefined,
    rows: Object.fromEntries((s.radii ?? []).map((entry) => [entry.atom, entry.radius])),
    rowsFor: s.radii === undefined || s.radii.length === 0 ? null : s.radii.map((entry) => `${entry.atom}:${entry.element}`).join(","),
    nn: s.nn_factor !== undefined,
    factor: s.nn_factor ?? NO_SPHERES.factor,
  };
  return {
    ...BLANK,
    symmetry,
    radii: s.set_radii === true ? "set" : "file",
    precision: text(s.precision, "1") as Fields["precision"],
    functional: s.functional ?? "PBE",
    spin: yes(s.spin_polarized),
    moments: s.moments ?? "",
    fixedMoment: s.fixed_moment ?? "",
    spinOperation: s.spin_operation ?? "",
    hubbard: s.hubbard === undefined ? "no" : "yes",
    doubleCounting: s.hubbard?.double_counting ?? "fll",
    shells:
      s.hubbard === undefined
        ? BLANK.shells
        : s.hubbard.shells.map((shell) => ({ atom: text(shell.atom ?? shell.element), shell: shell.shell, u: String(shell.u_ev), j: shell.j_ev === undefined || shell.j_ev === 0 ? "" : String(shell.j_ev) })),
    bands: yes(s.band_structure),
    bandPath: s.band_path ?? "",
    bandAtom: text(s.band_weight_atom),
    bandPart: s.band_weight_part ?? "total",
    dos: yes(s.density_of_states),
    dosKpoints: text(s.dos_kpoints),
    optics:
      s.optical_spectra === true
        ? { wanted: "yes", kpoints: text(s.optics_kpoints), above: text(s.optics_above_fermi_ry), broadening: text(s.optics_broadening_ev), shift: text(s.optics_shift_ev), drude: text(s.optics_drude_ev), finer: text(s.optics_finer) }
        : NO_OPTICS,
    kpoints: text(s.kpoints),
    divisions: triple(s.kmesh, ["", "", ""]),
    kshift: s.kmesh_shift === false ? "centre" : "shifted",
    rkmax: s.rkmax ?? "",
    broadening: s.broadening ?? "",
    energyLimit: s.energy_limit ?? "",
    chargeLimit: s.charge_limit ?? "",
    iterations: text(s.max_iterations),
    kind,
    ...(positions === undefined
      ? {}
      : {
          method: positions.method ?? BLANK.method,
          forceLimit: text(positions.force_threshold_ev_angstrom, BLANK.forceLimit),
          geometries: text(positions.max_steps, BLANK.geometries),
          largestStep: text(positions.max_displacement_bohr, BLANK.largestStep),
          fixedAtoms: (positions.fixed_atoms ?? []).join(","),
          layerLow: text(positions.fixed_layer?.[0]),
          layerHigh: text(positions.fixed_layer?.[1]),
        }),
    ...(volumes === undefined
      ? {}
      : {
          volumeRange: String(volumes.range_percent),
          volumePoints: String(volumes.points),
          eosOrder: volumes.order === 2 ? ("2" as const) : ("3" as const),
          refinements: text(volumes.refinements, BLANK.refinements),
          volumeTolerance: text(volumes.tolerance_percent, BLANK.volumeTolerance),
        }),
    ...(shape === undefined
      ? {}
      : {
          shapeRange: String(shape.range_percent),
          shapeRatio: shape.ratio === "b/a" && volumes === undefined ? ("b/a" as const) : ("c/a" as const),
          shapePoints: String(shape.points),
          refinements: text(shape.refinements, BLANK.refinements),
          shapeTolerance: text(shape.tolerance_percent, BLANK.shapeTolerance),
        }),
    reduction: s.radius_reduction ?? "",
    spheres,
    ...(phonons === undefined
      ? {}
      : {
          supercell: triple(phonons.supercell, BLANK.supercell),
          displacement: text(phonons.displacement_angstrom, BLANK.displacement),
          qMesh: triple(phonons.q_mesh, BLANK.qMesh),
          highestTemperature: text(phonons.max_temperature, BLANK.highestTemperature),
          cellsAtOnce: text(phonons.cells_at_once, BLANK.cellsAtOnce),
          born: born === undefined ? ("no" as const) : ("yes" as const),
          bornMesh: triple(born?.k_mesh, BLANK.bornMesh),
          dielectric: (born?.dielectric ?? []).join(","),
          dielectricFrom: born?.dielectric_calculated === undefined ? ("given" as const) : ("calculated" as const),
          dielectricPoints: text(born?.dielectric_calculated?.k_points),
          dielectricAbove: text(born?.dielectric_calculated?.above_fermi_ry, BLANK.dielectricAbove),
          raman: phonons.raman === undefined ? ("no" as const) : ("yes" as const),
          ramanPoints: text(phonons.raman?.k_points),
          ramanAbove: text(phonons.raman?.above_fermi_ry, BLANK.ramanAbove),
          ramanFiner: text(phonons.raman?.finer),
        }),
  };
}
