import type { Tone } from "../components/ui/Status";
import type { CalculationSettings, JobState, JobSummary } from "../types/api";

export const JOB_STATES: Record<JobState, { tone: Tone; label: string }> = {
  queued: { tone: "neutral", label: "Queued" },
  running: { tone: "running", label: "Running" },
  completed: { tone: "success", label: "Completed" },
  failed: { tone: "error", label: "Failed" },
  cancelled: { tone: "neutral", label: "Cancelled" },
  interrupted: { tone: "warning", label: "Interrupted" },
};

export function isFinal(state: JobState): boolean {
  return state !== "queued" && state !== "running";
}

/** What a job is doing or how it ended, in words. Nothing here is computed: it restates the record of the engine. */
export function activity(summary: JobSummary): string {
  const { job, stage, program, cycle, iterations, result } = summary;
  switch (job.state) {
    case "queued":
      // the backend says so if it is the memory the job waits for
      if (job.message !== "") return job.message.startsWith("waits ") ? `Waiting ${job.message.slice("waits ".length)}` : job.message;
      return summary.post_processing ? "Waiting for a free place, for what was asked afterwards" : "Waiting for a free place";
    case "running":
      if (stage === "phonons") return "Phonons from the forces (Phonopy)";
      if (job.phonon_options != null && summary.displacements_of != null) {
        // several cells at the same time: which one an iteration belongs to changes from line to line
        const together = job.phonon_options.includes("-at-once");
        const cell = together
          ? `Displaced cells, several at the same time: ${summary.displacements ?? 0} of ${summary.displacements_of} finished`
          : `Displaced cell ${Math.min((summary.displacements ?? 0) + 1, summary.displacements_of)} of ${summary.displacements_of}`;
        if (together && (summary.displacements ?? 0) < (summary.displacements_of ?? 0)) return `${cell}${job.stop_requested ? "; they stop after the iteration they are in" : ""}`;
        if (stage === "scf") return `${cell}: SCF iteration ${cycle ?? iterations + 1}${program === null ? "" : `, ${program}`}${job.stop_requested ? "; stops when it is finished" : ""}`;
        return `${cell}: initialisation`;
      }
      if (stage === "scf") return `SCF iteration ${cycle ?? iterations + 1}${program === null ? "" : `, ${program}`}${job.stop_requested ? "; stops when it is finished" : ""}`;
      if (stage === "bands") return "Band structure along the path";
      if (stage === "dos") return "Densities of states";
      if (stage === "optics") return "Optical spectra on their k-mesh";
      if (summary.post_processing) return "Starting what was asked afterwards";
      return stage === "init" ? "Initialisation" : "Starting";
    case "completed":
      if (job.phonon_options != null && result === "converged") return `Phonons from ${summary.displacements ?? 0} displaced cell${summary.displacements === 1 ? "" : "s"}`;
      if (result === "converged") return `Converged after ${iterations} iteration${iterations === 1 ? "" : "s"}`;
      if (result === "not_converged") return `Not converged after ${iterations} iterations`;
      return result === "stopped" ? `Stopped after ${iterations} iteration${iterations === 1 ? "" : "s"}` : "Ended";
    case "failed":
    case "interrupted":
      return job.message;
    case "cancelled":
      return iterations > 0 ? `Cancelled after ${iterations} iteration${iterations === 1 ? "" : "s"}` : "Cancelled";
  }
}

/** The parts of the charge of an atom that can weight the bands. */
export const PARTS = [
  { value: "total", label: "Whole charge in the sphere" },
  { value: "s", label: "s" },
  { value: "p", label: "p" },
  { value: "d", label: "d" },
  { value: "f", label: "f" },
] as const;

/** Checks the corners of a path of bands the way the backend reads them; returns the message to show, or null. */
export function bandPathError(text: string): string | null {
  const value = text.trim();
  if (value === "") return null;
  return /^[A-Za-z0-9_'+]+(\s+[-+]?[0-9./]+){3}(\s*[,|]\s*[A-Za-z0-9_'+]+(\s+[-+]?[0-9./]+){3})+\s*$/.test(value)
    ? null
    : "The path is a list of corners, each a name and three coordinates, such as: GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 1/2, GAMMA 0 0 0";
}

export function formatDuration(seconds: number | null): string {
  if (seconds === null) return "–";
  const whole = Math.round(seconds);
  if (whole < 60) return `${whole} s`;
  const minutes = Math.floor(whole / 60);
  if (minutes < 60) return `${minutes} min ${whole % 60} s`;
  return `${Math.floor(minutes / 60)} h ${minutes % 60} min`;
}

/** Checks a decimal setting the way the backend does; returns the message to show, or null. */
export function decimalError(text: string, what: string): string | null {
  const value = text.trim();
  if (value === "") return null;
  return /^(\d+\.?\d*|\.\d+)$/.test(value) && Number(value) > 0 ? null : `${what} must be a positive decimal number such as 0.0001.`;
}

/**
 * What is wrong with the operation between the spins of an antiferromagnet, if anything: the word "auto", a
 * translation "X,Y,Z" or three rows "R R R T" separated by semicolons; it needs starting moments up and down and no fixed moment.
 */
export function spinOperationError(text: string, moments: string, fixedMoment: string): string | null {
  const decimal = /^-?(\d+\.?\d*|\.\d+)$/;
  const found = text.trim() === "auto";
  const rows = text.split(";").map((row) => row.trim().split(/\s+/));
  const translation = text.split(",").map((word) => word.trim());
  const isRows = rows.length === 3 && rows.every((row) => row.length === 4 && row.slice(0, 3).every((word) => /^(-?1|0)$/.test(word)) && decimal.test(row[3] ?? ""));
  const isTranslation = !text.includes(";") && translation.length === 3 && translation.every((word) => decimal.test(word));
  if (!found && !isRows && !isTranslation) return "The operation is the word auto, a translation such as 0.5,0.5,0.5, or three rows such as 0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5.";
  if (!(moments.includes("u") && moments.includes("d"))) return "An operation between the spins needs starting moments with atoms up and down, such as ud.";
  if (fixedMoment.trim() !== "") return "An operation between the spins does not go with a fixed spin moment.";
  return null;
}

/** One row of the Hubbard U section of a new calculation, as typed. */
export interface HubbardRow {
  atom: string;
  shell: "d" | "f";
  u: string;
  j: string;
}

const DECIMAL = /^(\d+\.?\d*|\.\d+)$/;

/** What is wrong with a shell of Hubbard U as typed, or null. `row` counts from one. */
export function hubbardRowError(entry: HubbardRow, row: number): string | null {
  const atom = entry.atom.trim();
  if (atom === "") return `Shell ${row}: name the element (such as Ni) or the number of the atom.`;
  if (!/^[A-Za-z]{1,2}$/.test(atom) && !/^[1-9]\d*$/.test(atom)) return `Shell ${row}: the atom is the symbol of an element, such as Ni, or the number of an inequivalent atom, from 1.`;
  const u = entry.u.trim();
  if (u === "") return `Shell ${row}: U is needed. No value is assumed.`;
  if (!DECIMAL.test(u) || !(Number(u) > 0 && Number(u) <= 30)) return `Shell ${row}: U must be above 0 and at most 30 eV.`;
  const j = entry.j.trim();
  if (j !== "" && (!DECIMAL.test(j) || Number(j) > Number(u))) return `Shell ${row}: J must be between 0 and U.`;
  return null;
}

/** The first error of the shells of Hubbard U, a shell given twice included. */
export function hubbardError(rows: readonly HubbardRow[]): string | null {
  if (rows.length === 0) return "Hubbard U needs at least one shell.";
  for (const [index, entry] of rows.entries()) {
    const error = hubbardRowError(entry, index + 1);
    if (error !== null) return error;
  }
  const keys = rows.map((entry) => `${entry.atom.trim().toLowerCase()} ${entry.shell}`);
  const twice = keys.find((key, index) => keys.indexOf(key) !== index);
  return twice === undefined ? null : `The shell ${twice} is given twice.`;
}

const DOUBLE_COUNTING: Record<string, string> = {
  fll: "fully localized limit",
  amf: "around the mean field",
  hmf: "mean field Hubbard",
};

/** The options -hubbard … -dc … of a job in words, or null if they are not of that form. */
export function describeHubbard(options: readonly string[]): string | null {
  const shells = options[options.indexOf("-hubbard") + 1];
  if (!options.includes("-hubbard") || shells === undefined) return null;
  const scheme = options.includes("-dc") ? options[options.indexOf("-dc") + 1] : "fll";
  const words = shells.split(";").map((word) => {
    const [atom, shell, u, j] = word.split(":");
    if (atom === undefined || shell === undefined || u === undefined) return word;
    const who = /^\d+$/.test(atom) ? `atom ${atom}` : atom;
    return `${who} ${shell}: U = ${u} eV, J = ${j ?? "0"} eV`;
  });
  return `${words.join("; ")} (double counting: ${DOUBLE_COUNTING[scheme ?? ""] ?? scheme ?? "–"})`;
}

/** Checks a decimal number within limits, both included; returns the message to show, or null. Empty is no error. */
export function rangeError(text: string, what: string, low: number, high: number): string | null {
  const value = text.trim();
  if (value === "") return null;
  return /^(\d+\.?\d*|\.\d+)$/.test(value) && Number(value) >= low && Number(value) <= high ? null : `${what} must be a decimal number from ${low} to ${high}.`;
}

/** What the dialogs hold for the optical spectra: the texts of their fields. */
export interface OpticsChoice {
  wanted: "no" | "yes";
  kpoints: string;
  above: string;
  broadening: string;
  shift: string;
  drude: string;
  /** How many times finer the mesh of the transitions is than the k-points (k·p); empty for the k-points themselves. */
  finer: string;
}

export const NO_OPTICS: OpticsChoice = { wanted: "no", kpoints: "", above: "", broadening: "", shift: "", drude: "", finer: "" };

/** What is wrong with the choices for the optical spectra, field by field, as the backend checks them. */
export function opticsErrors(choice: OpticsChoice): { kpoints: string | null; above: string | null; broadening: string | null; shift: string | null; drude: string | null; finer: string | null } {
  if (choice.wanted !== "yes") return { kpoints: null, above: null, broadening: null, shift: null, drude: null, finer: null };
  return {
    kpoints: choice.kpoints.trim() === "" ? "The number of k-points is needed." : integerError(choice.kpoints, "The number of k-points", 10, 1000000),
    above: rangeError(choice.above, "The upper limit of the states", 0.5, 50),
    broadening: rangeError(choice.broadening, "The broadening", 0, 5),
    shift: rangeError(choice.shift, "The shift", 0, 20),
    drude:
      choice.drude.trim() !== "" && choice.shift.trim() !== "" && Number(choice.shift) > 0
        ? "A shift is for a crystal with a gap, a Drude term for a metal: give one of the two."
        : rangeError(choice.drude, "The damping of the Drude term", 0.001, 5),
    finer: integerError(choice.finer, "The factor of the finer mesh", 2, 15),
  };
}

/** The settings the choices stand for; what is left empty is not sent, and the engine takes its default. */
export function opticsSettings(choice: OpticsChoice): Pick<CalculationSettings, "optical_spectra" | "optics_kpoints" | "optics_above_fermi_ry" | "optics_broadening_ev" | "optics_shift_ev" | "optics_drude_ev" | "optics_finer"> {
  if (choice.wanted !== "yes") return {};
  return {
    optical_spectra: true,
    optics_kpoints: Number(choice.kpoints),
    ...(choice.above.trim() === "" ? {} : { optics_above_fermi_ry: Number(choice.above) }),
    ...(choice.broadening.trim() === "" ? {} : { optics_broadening_ev: Number(choice.broadening) }),
    ...(choice.shift.trim() === "" ? {} : { optics_shift_ev: Number(choice.shift) }),
    ...(choice.drude.trim() === "" ? {} : { optics_drude_ev: Number(choice.drude) }),
    ...(choice.finer.trim() === "" ? {} : { optics_finer: Number(choice.finer) }),
  };
}

export function integerError(text: string, what: string, min: number, max: number): string | null {
  const value = text.trim();
  if (value === "") return null;
  const number = Number(value);
  return /^\d+$/.test(value) && number >= min && number <= max ? null : `${what} must be a whole number from ${min} to ${max}.`;
}

/** 1 THz in cm⁻¹ and in meV. */
export const CM_PER_THZ = 33.3564095198152;
export const MEV_PER_THZ = 4.135667696;

export type FrequencyUnit = "THz" | "cm-1" | "meV";

/** A frequency in THz in the unit asked for. */
export function inUnit(thz: number, unit: FrequencyUnit): number {
  return unit === "THz" ? thz : unit === "cm-1" ? thz * CM_PER_THZ : thz * MEV_PER_THZ;
}

/** The three whole numbers of a supercell or q-mesh, or what is wrong with them. */
export function tripleError(values: readonly string[], what: string, low: number, high: number): string | null {
  if (values.some((text) => text.trim() === "")) return `${what} needs all three numbers.`;
  return values.every((text) => /^\d+$/.test(text.trim()) && Number(text) >= low && Number(text) <= high) ? null : `${what} is three whole numbers from ${low} to ${high}.`;
}

/** The dispersion as a table: distance along the path, then one column for each branch, in THz. */
export function dispersionCsv(dispersion: { distances: readonly number[]; ticks: readonly { distance: number; label: string }[]; branches: readonly (readonly number[])[] }): string {
  const head = ["distance", "point", ...dispersion.branches.map((_, index) => `branch_${index + 1}_THz`)].join(",");
  const rows = dispersion.distances.map((distance, at) => {
    const tick = dispersion.ticks.find((entry) => entry.distance === distance);
    return [distance, tick === undefined ? "" : `"${tick.label}"`, ...dispersion.branches.map((branch) => branch[at] ?? "")].join(",");
  });
  return `${[head, ...rows].join("\n")}\n`;
}

/** Several columns of equal length as a table. */
export function columnsCsv(columns: readonly { name: string; values: readonly number[] }[]): string {
  const length = Math.max(0, ...columns.map((column) => column.values.length));
  const rows = Array.from({ length }, (_, at) => columns.map((column) => column.values[at] ?? "").join(","));
  return `${[columns.map((column) => column.name).join(","), ...rows].join("\n")}\n`;
}
