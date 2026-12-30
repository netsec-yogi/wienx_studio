import { describe, expect, it } from "vitest";
import type { JobSummary } from "../types/api";
import { activity, columnsCsv, decimalError, dispersionCsv, formatDuration, integerError, inUnit, isFinal, spinOperationError, tripleError } from "./jobs";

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

describe("phonons", () => {
  it("converts frequencies and nothing else", () => {
    expect(inUnit(15.45, "THz")).toBe(15.45);
    expect(inUnit(15.45, "cm-1")).toBeCloseTo(515.36, 2);
    expect(inUnit(15.45, "meV")).toBeCloseTo(63.896, 3);
  });

  it("checks the three numbers of a supercell", () => {
    expect(tripleError(["2", "2", "2"], "The supercell", 1, 6)).toBeNull();
    expect(tripleError(["2", "", "2"], "The supercell", 1, 6)).toBe("The supercell needs all three numbers.");
    expect(tripleError(["2", "7", "2"], "The supercell", 1, 6)).toBe("The supercell is three whole numbers from 1 to 6.");
    expect(tripleError(["2", "1.5", "2"], "The supercell", 1, 6)).toBe("The supercell is three whole numbers from 1 to 6.");
  });

  it("writes dispersion and columns as tables", () => {
    const csv = dispersionCsv({ distances: [0, 0.1, 0.1], ticks: [{ distance: 0, label: "GAMMA" }, { distance: 0.1, label: "X|K" }], branches: [[0, 4.2, 4], [15, 13.8, 13.9]] });
    expect(csv).toBe('distance,point,branch_1_THz,branch_2_THz\n0,"GAMMA",0,15\n0.1,"X|K",4.2,13.8\n0.1,"X|K",4,13.9\n');
    expect(columnsCsv([{ name: "t", values: [0, 10] }, { name: "c", values: [0, 0.04] }])).toBe("t,c\n0,0\n10,0.04\n");
  });

  it("says which displaced cell a phonon calculation is at", () => {
    const base = { job: { state: "running", message: "", stop_requested: false, phonon_options: ["-phonons", "2,2,2"] }, stage: "scf", program: "lapw1", cycle: 4, iterations: 3, result: null, post_processing: false, displacements: 1, displacements_of: 3 } as unknown as JobSummary;
    expect(activity(base)).toBe("Displaced cell 2 of 3: SCF iteration 4, lapw1");
    expect(activity({ ...base, stage: "init" })).toBe("Displaced cell 2 of 3: initialisation");
    // several at the same time: no single cell, iteration or program to name
    const together = { ...base, job: { ...base.job, phonon_options: ["-phonons", "2,2,2", "-at-once", "2"] } };
    expect(activity(together)).toBe("Displaced cells, several at the same time: 1 of 3 finished");
    expect(activity({ ...together, job: { ...together.job, stop_requested: true } })).toBe("Displaced cells, several at the same time: 1 of 3 finished; they stop after the iteration they are in");
    expect(activity({ ...base, stage: "phonons" })).toBe("Phonons from the forces (Phonopy)");
    expect(activity({ ...base, job: { ...base.job, state: "completed" }, result: "converged", displacements: 3 })).toBe("Phonons from 3 displaced cells");
  });
});
