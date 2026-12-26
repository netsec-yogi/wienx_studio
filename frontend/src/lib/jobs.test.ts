import { describe, expect, it } from "vitest";
import type { JobSummary } from "../types/api";
import { activity, decimalError, formatDuration, integerError, isFinal, spinOperationError } from "./jobs";

const summary = (change: Partial<JobSummary>, job: Partial<JobSummary["job"]> = {}): JobSummary => ({
  job: {
    id: "j",
    project_id: "p",
    name: "n",
    state: "running",
    message: "",
    created_at: "2026-12-25T10:00:00Z",
    started_at: null,
    finished_at: null,
    init_options: [],
    scf_options: [],
    set_radii: false,
    find_symmetry: false,
    symmetry_tolerance: null,
    from_structure: false,
    threads: null,
    pid: null,
    exit_code: null,
    continued: 0,
    stop_requested: false,
    usage: null,
    displaced: 0,
    ...job,
  },
  elapsed_seconds: null,
  can_continue: false,
  can_post_process: false,
  post_processing: false,
  estimated_memory_bytes: null,
  stage: null,
  program: null,
  cycle: null,
  iterations: 0,
  energy: null,
  distance: null,
  result: null,
  ...change,
});

describe("words for the state of a job", () => {
  it("restates what the engine recorded", () => {
    expect(activity(summary({}))).toBe("Starting");
    expect(activity(summary({ stage: "init" }))).toBe("Initialisation");
    expect(activity(summary({ stage: "scf", cycle: 3, program: "lapw1", iterations: 2 }))).toBe("SCF iteration 3, lapw1");
    expect(activity(summary({ stage: "scf", cycle: 3, program: "lapw1", iterations: 2 }, { stop_requested: true }))).toBe("SCF iteration 3, lapw1; stops when it is finished");
    expect(activity(summary({}, { state: "queued" }))).toBe("Waiting for a free place");
    expect(activity(summary({}, { state: "queued", message: "waits for memory: 300 MiB (needed in its earlier run), 120 MiB free on this machine" }))).toBe(
      "Waiting for memory: 300 MiB (needed in its earlier run), 120 MiB free on this machine",
    );
    expect(activity(summary({ iterations: 7, result: "converged" }, { state: "completed" }))).toBe("Converged after 7 iterations");
    expect(activity(summary({ iterations: 40, result: "not_converged" }, { state: "completed" }))).toBe("Not converged after 40 iterations");
    expect(activity(summary({}, { state: "failed", message: "nn reports an error" }))).toBe("nn reports an error");
    expect(activity(summary({ iterations: 1 }, { state: "cancelled" }))).toBe("Cancelled after 1 iteration");
    expect(activity(summary({}, { state: "queued" }))).toMatch(/Waiting/);
  });

  it("knows which states are final", () => {
    expect(["queued", "running", "completed", "failed", "cancelled", "interrupted"].map((s) => isFinal(s as JobSummary["job"]["state"]))).toEqual([
      false,
      false,
      true,
      true,
      true,
      true,
    ]);
  });
});

describe("durations and settings", () => {
  it("writes run times in words", () => {
    expect([formatDuration(null), formatDuration(7.2), formatDuration(90), formatDuration(3725)]).toEqual(["–", "7 s", "1 min 30 s", "1 h 2 min"]);
  });

  it("accepts the numbers the backend accepts", () => {
    expect(decimalError("", "x")).toBeNull();
    expect(decimalError("0.0001", "x")).toBeNull();
    expect(decimalError("7", "x")).toBeNull();
    expect(decimalError("1e-4", "The limit")).toBe("The limit must be a positive decimal number such as 0.0001.");
    expect(decimalError("0", "x")).not.toBeNull();
    expect(decimalError("-1", "x")).not.toBeNull();
    expect(integerError("", "x", 1, 500)).toBeNull();
    expect(integerError("40", "x", 1, 500)).toBeNull();
    expect(integerError("0", "x", 1, 500)).not.toBeNull();
    expect(integerError("2.5", "x", 1, 500)).not.toBeNull();
    expect(integerError("501", "Iterations", 1, 500)).toBe("Iterations must be a whole number from 1 to 500.");
    // the operation between the spins of an antiferromagnet
    expect(spinOperationError("0.5,0.5,0.5", "ud", "")).toBeNull();
    expect(spinOperationError(" -.5 , 0, 0.25", "udn", "")).toBeNull();
    expect(spinOperationError("0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5", "udnn", "")).toBeNull();
    expect(spinOperationError(" auto ", "ud", "")).toBeNull();
    expect(spinOperationError("auto", "uu", "")).toMatch(/atoms up and down/);
    expect(spinOperationError("automatic", "ud", "")).toMatch(/the word auto/);
    expect(spinOperationError("0.5,0.5", "ud", "")).toMatch(/translation such as/);
    expect(spinOperationError("0 -1 0 0.5; 1 0 0 0.5", "ud", "")).toMatch(/three rows/);
    expect(spinOperationError("0 -2 0 0.5; 1 0 0 0.5; 0 0 1 0.5", "ud", "")).toMatch(/three rows/);
    expect(spinOperationError("0.5,0.5,1e0", "ud", "")).toMatch(/translation such as/);
    expect(spinOperationError("0.5,0.5,0.5", "uu", "")).toMatch(/atoms up and down/);
    expect(spinOperationError("0.5,0.5,0.5", "", "")).toMatch(/atoms up and down/);
    expect(spinOperationError("0.5,0.5,0.5", "ud", "0")).toMatch(/fixed spin moment/);
  });
});
