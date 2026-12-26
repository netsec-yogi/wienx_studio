import type { Tone } from "../components/ui/Status";
import type { JobState, JobSummary } from "../types/api";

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
      if (stage === "scf") return `SCF iteration ${cycle ?? iterations + 1}${program === null ? "" : `, ${program}`}${job.stop_requested ? "; stops when it is finished" : ""}`;
      if (stage === "bands") return "Band structure along the path";
      if (stage === "dos") return "Densities of states";
      if (summary.post_processing) return "Starting what was asked afterwards";
      return stage === "init" ? "Initialisation" : "Starting";
    case "completed":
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

export function integerError(text: string, what: string, min: number, max: number): string | null {
  const value = text.trim();
  if (value === "") return null;
  const number = Number(value);
  return /^\d+$/.test(value) && number >= min && number <= max ? null : `${what} must be a whole number from ${min} to ${max}.`;
}
