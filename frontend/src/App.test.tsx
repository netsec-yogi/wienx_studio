// @vitest-environment jsdom
import { cleanup, fireEvent, render, screen, waitFor, within } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import { App } from "./App";
import { formatBytes } from "./lib/format";
import { cornerName } from "./pages/jobs/BandPlot";
import { JOB, PHONONS, PROJECT, SETTINGS, installFakeBackend } from "./test/fakeBackend";
import type { BandStructure, CalculationSettings, DensityOfStates, EquationOfState, GeometryRecord, JobDetail, OpticalComponent, OpticalSpectra, PlasmaFrequencyMesh, ShapeFit, SurfaceFit } from "./types/api";

beforeEach(() => {
  window.localStorage.clear();
  window.location.hash = "";
  vi.stubGlobal("matchMedia", (query: string) => ({ matches: false, media: query, addEventListener: vi.fn(), removeEventListener: vi.fn() }));
});

afterEach(() => {
  cleanup();
  vi.unstubAllGlobals();
});

describe("WienX Studio against a contract-shaped test backend", () => {
  it("shows the dashboard with figures read from the backend", async () => {
    installFakeBackend();
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "Dashboard" })).toBeTruthy();
    expect(await screen.findByRole("link", { name: /Fixture project/ })).toBeTruthy();
    expect(await screen.findByText("No calculation is running")).toBeTruthy();
    const status = within(screen.getByLabelText("Status bar"));
    await waitFor(() => expect(status.getByText("connected")).toBeTruthy());
    expect(status.getByText("WienX 0.1.0-test")).toBeTruthy();
    await waitFor(() => expect(status.getByText("13 %")).toBeTruthy());
    expect(status.getByText("4.00 GiB / 16.0 GiB")).toBeTruthy();
    expect(document.documentElement.dataset.theme).toBe("light");
  });

  it("says so when the backend is unreachable and recovers on retry", async () => {
    const backend = installFakeBackend({ down: true });
    render(<App />);
    expect(await screen.findByRole("heading", { name: "Backend unavailable" })).toBeTruthy();
    expect(within(screen.getByLabelText("Status bar")).getByText("unavailable")).toBeTruthy();
    backend.state.down = false;
    fireEvent.click(screen.getByRole("button", { name: "Retry" }));
    expect(await screen.findByRole("heading", { level: 1, name: "Dashboard" })).toBeTruthy();
  });

  it("runs the first-run introduction once and stores that it is done", async () => {
    const backend = installFakeBackend({ settings: { ...SETTINGS, onboarding_done: false } });
    render(<App />);
    const dialog = await screen.findByRole("dialog");
    expect(within(dialog).getByText(/This version lets you/).textContent).toContain("never shows made-up results");
    fireEvent.click(within(dialog).getByRole("button", { name: "Next" }));
    expect(await within(dialog).findByText("Fixture CPU 9000")).toBeTruthy();
    fireEvent.click(within(dialog).getByRole("button", { name: "Skip" }));
    await waitFor(() => expect(screen.queryByRole("dialog")).toBeNull());
    await waitFor(() => expect(backend.requests("PUT", "/settings")).toHaveLength(1));
    expect(backend.requests("PUT", "/settings")[0]?.body).toMatchObject({ onboarding_done: true, theme: "light" });
  });

  it("guides to project creation when there are no projects, and creates one", async () => {
    const backend = installFakeBackend({ projects: [] });
    render(<App />);
    fireEvent.click(await screen.findByRole("button", { name: "Create your first project" }));
    const dialog = await screen.findByRole("dialog");
    fireEvent.click(within(dialog).getByRole("button", { name: "Create project" }));
    expect(await within(dialog).findByText("A project needs a name.")).toBeTruthy();
    expect(backend.requests("POST", "/projects")).toHaveLength(0);
    fireEvent.change(within(dialog).getByLabelText("Name"), { target: { value: "  Diamond  " } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Create project" }));
    expect(await screen.findByRole("heading", { level: 1, name: "Diamond" })).toBeTruthy();
    expect(backend.requests("POST", "/projects")[0]?.body).toEqual({ name: "Diamond", material: "", description: "" });
    expect(window.location.hash).toBe("#/projects/p-new");
  });

  it("opens the command palette with Ctrl+K, filters and navigates with the keyboard", async () => {
    installFakeBackend();
    render(<App />);
    await screen.findByRole("heading", { level: 1, name: "Dashboard" });
    fireEvent.keyDown(window, { key: "k", ctrlKey: true });
    const input = await screen.findByRole("combobox", { name: "Search commands" });
    fireEvent.change(input, { target: { value: "sys mon" } });
    const options = within(screen.getByRole("listbox", { name: "Commands" })).getAllByRole("option");
    expect(options[0]?.textContent).toContain("Go to System Monitor");
    expect(options[0]?.getAttribute("aria-selected")).toBe("true");
    fireEvent.keyDown(input, { key: "Enter" });
    expect(await screen.findByRole("heading", { level: 1, name: "System Monitor" })).toBeTruthy();
    expect(screen.queryByRole("combobox", { name: "Search commands" })).toBeNull();
    expect(await screen.findByText("Fixture CPU 9000")).toBeTruthy();
  });

  it("reports verification as not executed until it is run, then shows measured values", async () => {
    const backend = installFakeBackend();
    window.location.hash = "#/validation";
    render(<App />);
    expect(await screen.findByRole("heading", { name: "Not executed" })).toBeTruthy();
    expect(screen.queryByText("Passed")).toBeNull();
    fireEvent.click(screen.getByRole("button", { name: "Run numerical verification" }));
    expect(await screen.findByText("1.50 × 10⁻¹³")).toBeTruthy();
    expect(screen.getByText("1.00 × 10⁻¹⁰")).toBeTruthy();
    expect(screen.getAllByText("Passed")).toHaveLength(1);
    expect(screen.getAllByText("Failed")).toHaveLength(1);
    expect(backend.requests("POST", "/system/verification/run")).toHaveLength(1);
    expect(await screen.findByText("Implemented, not validated")).toBeTruthy();
  });

  it("lists real feature status on a page whose engine does not exist", async () => {
    installFakeBackend();
    window.location.hash = "#/calculations";
    render(<App />);
    expect(await screen.findByText("Not available in this version.")).toBeTruthy();
    expect(await screen.findByRole("rowheader", { name: "SCF cycle" })).toBeTruthy();
    expect(screen.queryByRole("rowheader", { name: "CIF import" })).toBeNull();
    expect(screen.getByText("Planned")).toBeTruthy();
  });

  it("edits a structure through the backend, with undo and an honest 3D fallback", async () => {
    vi.spyOn(console, "error").mockImplementation(() => undefined);
    vi.spyOn(HTMLCanvasElement.prototype, "getContext").mockReturnValue(null);
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/structure";
    render(<App />);

    // jsdom has no WebGL: the view must say so while the editor keeps working.
    expect(await screen.findByText("The 3D view is not available.", undefined, { timeout: 5000 })).toBeTruthy();
    expect(backend.requests("GET", "/projects/p1/structure")).toHaveLength(1);
    const strip = within(screen.getByLabelText("Structure summary"));
    expect(strip.getByText("NaCl")).toBeTruthy();
    expect(strip.getByText("179.406 Å³")).toBeTruthy();
    expect(screen.getByRole("button", { name: "Save" }).hasAttribute("disabled")).toBe(true);
    expect(screen.getByRole("button", { name: "Undo" }).hasAttribute("disabled")).toBe(true);

    // Clicking a validation issue selects its sites and opens the atom editor.
    fireEvent.click(screen.getByText("Fixture warning about site 2"));
    expect(await screen.findByText("2 of 2")).toBeTruthy();
    expect(screen.getByText("Explains why it matters.")).toBeTruthy();

    // Moving the atom is a backend operation with an explicit coordinate system.
    // The first "u" field belongs to the selected atom; the second one to the "Add atom" form.
    const [u] = screen.getAllByLabelText("u (fractional)");
    if (u === undefined) throw new Error("the coordinate field is missing");
    fireEvent.change(u, { target: { value: "0.25" } });
    fireEvent.click(screen.getByRole("button", { name: "Move atom" }));
    await waitFor(() => expect(backend.requests("POST", "/structures/edit")).toHaveLength(1));
    expect(backend.requests("POST", "/structures/edit")[0]?.body).toMatchObject({
      structure: { name: "rock salt" },
      operation: { type: "move_site", index: 1, fractional: [0.25, 0.5, 0.5] },
    });
    expect(await screen.findByText("● Unsaved changes")).toBeTruthy();
    await waitFor(() => expect(screen.getByRole("button", { name: "Save" }).hasAttribute("disabled")).toBe(false));

    // Undo returns to the saved snapshot; redo and save follow.
    fireEvent.keyDown(window, { key: "z", ctrlKey: true });
    await waitFor(() => expect(screen.queryByText("● Unsaved changes")).toBeNull());
    fireEvent.keyDown(window, { key: "z", ctrlKey: true, shiftKey: true });
    expect(await screen.findByText("● Unsaved changes")).toBeTruthy();
    fireEvent.click(screen.getByRole("button", { name: "Save" }));
    await waitFor(() => expect(backend.requests("PUT", "/projects/p1/structure")).toHaveLength(1));
    await waitFor(() => expect(screen.queryByText("● Unsaved changes")).toBeNull());
  }, 20000);
});

describe("calculations", () => {
  it("starts a calculation from a struct file with the settings typed in", async () => {
    const backend = installFakeBackend();
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "Job Manager" })).toBeTruthy();
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = await screen.findByRole("dialog");

    // Nothing is sent while the form is incomplete or holds a number the backend would refuse.
    fireEvent.change(within(dialog).getByLabelText("Structure"), { target: { value: "file" } });
    fireEvent.change(within(dialog).getByLabelText("Energy convergence (Ry)"), { target: { value: "1e-4" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    expect(await within(dialog).findByText("Choose the struct file of the structure.")).toBeTruthy();
    expect(within(dialog).getByText("A calculation needs a name.")).toBeTruthy();
    expect(within(dialog).getByText("The energy limit must be a positive decimal number such as 0.0001.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);

    const file = new File(["struct text\n"], "si.struct", { type: "text/plain" });
    fireEvent.change(within(dialog).getByLabelText("Struct file"), { target: { files: [file] } });
    expect(await within(dialog).findByText(/si\.struct \(12 B\)/)).toBeTruthy();
    await waitFor(() => expect(within(dialog).getByLabelText<HTMLInputElement>("Name").value).toBe("si"));
    fireEvent.change(within(dialog).getByLabelText("Energy convergence (Ry)"), { target: { value: "0.00001" } });
    fireEvent.change(within(dialog).getByLabelText("k-points in the whole Brillouin zone"), { target: { value: "200" } });
    fireEvent.change(within(dialog).getByLabelText("Exchange-correlation functional"), { target: { value: "LDA" } });
    fireEvent.change(within(dialog).getByLabelText("Sphere radii"), { target: { value: "set" } });
    fireEvent.change(within(dialog).getByLabelText("Magnetism"), { target: { value: "yes" } });
    fireEvent.change(within(dialog).getByLabelText("Starting moments"), { target: { value: "up" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    expect(await within(dialog).findByText("The starting moments are one letter for each atom: u, d or n.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(within(dialog).getByLabelText("Starting moments"), { target: { value: "ud" } });
    fireEvent.change(within(dialog).getByLabelText("Fixed spin moment (μB)"), { target: { value: "0" } });
    // an operation between the spins: checked as it is typed, and not together with a fixed moment
    fireEvent.change(within(dialog).getByLabelText("Operation between the spins"), { target: { value: "0.5,0.5" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    expect(await within(dialog).findByText(/The operation is the word auto, a translation such as 0\.5,0\.5,0\.5/)).toBeTruthy();
    fireEvent.change(within(dialog).getByLabelText("Operation between the spins"), { target: { value: "0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5" } });
    expect(await within(dialog).findByText("An operation between the spins does not go with a fixed spin moment.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(within(dialog).getByLabelText("Operation between the spins"), { target: { value: "" } });
    // a band structure with a path of one's own: what is not a list of corners is not sent
    fireEvent.change(within(dialog).getByLabelText("Band structure"), { target: { value: "yes" } });
    fireEvent.change(within(dialog).getByLabelText("Path of the bands"), { target: { value: "GAMMA to X" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    expect(await within(dialog).findByText(/The path is a list of corners/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(within(dialog).getByLabelText("Path of the bands"), { target: { value: "GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 0.5, GAMMA 0 0 0" } });
    fireEvent.change(within(dialog).getByLabelText("Atom that weights the bands"), { target: { value: "2" } });
    fireEvent.change(within(dialog).getByLabelText("Part of its charge"), { target: { value: "d" } });
    fireEvent.change(within(dialog).getByLabelText("Densities of states"), { target: { value: "yes" } });
    fireEvent.change(within(dialog).getByLabelText("k-points for the densities of states"), { target: { value: "800" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    expect(backend.requests("POST", "/jobs")[0]?.body).toEqual({
      project_id: "p1",
      name: "si",
      struct_file: "struct text\n",
      settings: { precision: 1, functional: "LDA", kpoints: 200, energy_limit: "0.00001", max_iterations: 40, set_radii: true, spin_polarized: true, moments: "ud", fixed_moment: "0", band_structure: true, band_path: "GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 0.5, GAMMA 0 0 0", band_weight_atom: 2, band_weight_part: "d", density_of_states: true, dos_kpoints: 800 },
    });

    // The page of the new job says what the engine is doing and invents no numbers.
    expect(await screen.findByRole("heading", { level: 1, name: "si" })).toBeTruthy();
    expect(window.location.hash).toBe("#/jobs/j-new");
    expect(screen.getByText("Initialisation")).toBeTruthy();
    expect(screen.getByText(/No iteration is finished yet/)).toBeTruthy();
    expect(screen.getByText(/The calculation has not ended/)).toBeTruthy();
    expect(screen.getByRole("button", { name: "Cancel" })).toBeTruthy();

    // It can be asked to end after its iteration; the request is the backend's to carry out.
    fireEvent.click(screen.getByRole("button", { name: "Stop after this iteration" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs/j-new/stop")).toHaveLength(1));
    expect(await screen.findByRole("button", { name: "Stopping…" })).toHaveProperty("disabled", true);
    expect(screen.getByRole("button", { name: "Cancel" })).toBeTruthy();
  });

  it("starts an antiferromagnet with the operation between its spins", async () => {
    const backend = installFakeBackend();
    window.location.hash = "#/jobs";
    render(<App />);
    const [open] = await screen.findAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = await screen.findByRole("dialog");
    fireEvent.change(within(dialog).getByLabelText("Structure"), { target: { value: "file" } });
    const file = new File(["struct text\n"], "cr.struct", { type: "text/plain" });
    fireEvent.change(within(dialog).getByLabelText("Struct file"), { target: { files: [file] } });
    await waitFor(() => expect(within(dialog).getByLabelText<HTMLInputElement>("Name").value).toBe("cr"));
    // the field belongs to a spin-polarized calculation
    expect(within(dialog).queryByLabelText("Operation between the spins")).toBeNull();
    fireEvent.change(within(dialog).getByLabelText("Magnetism"), { target: { value: "yes" } });
    fireEvent.change(within(dialog).getByLabelText("Operation between the spins"), { target: { value: "0.5,0.5,0.5" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    expect(await within(dialog).findByText("An operation between the spins needs starting moments with atoms up and down, such as ud.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(within(dialog).getByLabelText("Starting moments"), { target: { value: "ud" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings).toMatchObject({ spin_polarized: true, moments: "ud", spin_operation: "0.5,0.5,0.5" });
    expect(sent.settings).not.toHaveProperty("fixed_moment");
    // the page of the job names the operation
    expect(await screen.findByRole("heading", { level: 1, name: "cr" })).toBeTruthy();
    expect(screen.getByText("Antiferromagnet")).toBeTruthy();
    expect(screen.getByText("0.5,0.5,0.5")).toBeTruthy();
  });

  it("starts a calculation from the structure of the project and leaves symmetry and radii to the engine", async () => {
    const backend = installFakeBackend({ projects: [PROJECT, { ...PROJECT, id: "p2", name: "Empty project", has_structure: false }] });
    window.location.hash = "#/jobs";
    render(<App />);
    const [open] = await screen.findAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = await screen.findByRole("dialog");
    expect(within(dialog).getByLabelText<HTMLSelectElement>("Structure").value).toBe("project");
    expect(within(dialog).getByLabelText<HTMLSelectElement>("Symmetry").value).toBe("find");
    expect(within(dialog).queryByLabelText("Sphere radii")).toBeNull();
    expect(within(dialog).queryByLabelText("Struct file")).toBeNull();
    fireEvent.change(within(dialog).getByLabelText("Name"), { target: { value: "from the project" } });

    // a project without a structure has nothing to start from
    fireEvent.change(within(dialog).getByLabelText("Project"), { target: { value: "p2" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    expect(await within(dialog).findByText(/This project has no structure yet/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);

    // positions typed with four decimals: the tolerance that goes with them is sent, nothing is decided here
    fireEvent.change(within(dialog).getByLabelText("Project"), { target: { value: "p1" } });
    fireEvent.change(within(dialog).getByLabelText("Symmetry"), { target: { value: "find4" } });
    fireEvent.click(within(dialog).getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    expect(backend.requests("POST", "/jobs")[0]?.body).toEqual({
      project_id: "p1",
      name: "from the project",
      settings: { precision: 1, functional: "PBE", energy_limit: "0.0001", max_iterations: 40, find_symmetry: true, symmetry_tolerance: "0.0002" },
    });
    expect(await screen.findByRole("heading", { level: 1, name: "from the project" })).toBeTruthy();
    expect(screen.getByText("of the project, written atom by atom")).toBeTruthy();
    expect(screen.getByText("found with tolerance 0.0002, atoms moved onto their sites, then sgroup")).toBeTruthy();
    expect(screen.getByText("set from the neighbour distances (setrmt)")).toBeTruthy();
  });

  it("shows a finished calculation as the engine recorded it, and deletes it", async () => {
    const backend = installFakeBackend({ jobs: [JOB] });
    window.location.hash = "#/jobs";
    render(<App />);
    const row = within(await screen.findByRole("row", { name: /Fixture run/ }));
    expect(row.getByText("Completed")).toBeTruthy();
    expect(row.getByText("Converged after 2 iterations")).toBeTruthy();
    expect(row.getByText("-1160.14339288")).toBeTruthy();
    expect(row.getByText("Fixture project")).toBeTruthy();
    expect(row.getByText("30 s")).toBeTruthy();
    fireEvent.click(row.getByRole("button", { name: "Fixture run" }));

    expect(await screen.findByRole("heading", { level: 1, name: "Fixture run" })).toBeTruthy();
    expect(screen.getByText("-1160.14339288 Ry")).toBeTruthy();
    expect(screen.getByText("0.603 eV")).toBeTruthy();
    expect(screen.getByText("-prec 1 -vxc PBE -ec 0.0001 -i 40")).toBeTruthy();
    // what its process used, as the backend measured it: 27 s of processor time in 30 s, 256 MiB at most
    expect(screen.getByText("27 s (0.90 cores busy on average)")).toBeTruthy();
    // and what the engine had expected before the cycle
    expect(screen.getByText("240 MiB, estimated by the engine before the cycle")).toBeTruthy();
    expect(screen.getByText(`largest ${formatBytes(268435456)}`)).toBeTruthy();
    const table = within(screen.getByRole("table", { name: "SCF iterations" }));
    expect(table.getAllByRole("row")).toHaveLength(3);
    expect(table.getByText("0.0456789")).toBeTruthy();
    expect(table.getAllByText("not tested")).toHaveLength(2);
    expect(screen.getByRole("img", { name: /Charge distance per iteration/ })).toBeTruthy();
    // a calculation without spin polarization has no moment, and none is shown
    expect(screen.queryByText(/Spin moment/)).toBeNull();

    fireEvent.click(screen.getByRole("tab", { name: "Output" }));
    expect(await screen.findByText(/converged after 2 iterations/)).toBeTruthy();
    fireEvent.click(screen.getByRole("tab", { name: "Files" }));
    fireEvent.click(await screen.findByRole("button", { name: "case.scf" }));
    expect((await screen.findByLabelText("Content of case.scf")).textContent).toBe(":ENE  : -1160.14339288\n");

    fireEvent.click(screen.getByRole("button", { name: "Delete" }));
    const confirm = await screen.findByRole("dialog");
    fireEvent.click(within(confirm).getByRole("button", { name: "Delete calculation" }));
    await waitFor(() => expect(backend.requests("DELETE", "/jobs/j1")).toHaveLength(1));
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
  });

  it("continues a calculation that was interrupted, and offers that only where the backend says it can go on", async () => {
    const stopped = {
      ...JOB,
      job: { ...JOB.job, id: "j-stopped", name: "stopped", state: "interrupted" as const, message: "the application ended while the job was running", exit_code: null },
      can_continue: true,
      can_post_process: false,
      result: null,
      end: null,
    };
    const backend = installFakeBackend({ jobs: [JOB, stopped] });
    window.location.hash = "#/jobs/j1";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    expect(screen.queryByRole("button", { name: "Continue" })).toBeNull();

    window.location.hash = "#/jobs/j-stopped";
    expect(await screen.findByRole("heading", { level: 1, name: "stopped" })).toBeTruthy();
    fireEvent.click(await screen.findByRole("button", { name: "Continue" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs/j-stopped/continue")).toHaveLength(1));
    // it waits in the queue again, says how often it was continued, and can be cancelled
    expect(await screen.findByText("once")).toBeTruthy();
    expect(screen.getByRole("button", { name: "Cancel" })).toBeTruthy();
    expect(screen.queryByRole("button", { name: "Continue" })).toBeNull();
  });

  it("shows the spin moment of a spin-polarized calculation as the engine recorded it", async () => {
    const records = JOB.iteration_records.map((record, index) => ({ ...record, moment: index === 0 ? "2.31012" : "2.21450" }));
    const magnetic = { ...JOB, job: { ...JOB.job, id: "j-fe", name: "iron" }, iteration_records: records, end: { result: "converged" as const, energy: "-2545.59418775", gap_ev: "0.0", moment: "2.21450" } };
    installFakeBackend({ jobs: [magnetic] });
    window.location.hash = "#/jobs/j-fe";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "iron" })).toBeTruthy();
    expect(screen.getByText("2.21450 μB")).toBeTruthy();
    const table = within(screen.getByRole("table", { name: "SCF iterations" }));
    expect(table.getByRole("columnheader", { name: "Spin moment (μB)" })).toBeTruthy();
    expect(table.getByText("2.31012")).toBeTruthy();
  });

  it("draws the band structure the engine wrote, and offers it only where one was asked for", async () => {
    const bands: BandStructure = {
      unit: "eV",
      fermi_level: 0,
      fermi_energy_ry: 0.3923813137,
      window: [-14, 8],
      spins: [
        {
          spin: null,
          distance: [0, 0.5, 1.0, 1.5, 2.0],
          ticks: [
            { distance: 0, label: "L" },
            { distance: 0.5, label: "GAMMA" },
            { distance: 1.0, label: "X" },
            { distance: 1.5, label: "K" },
            { distance: 2.0, label: "W" },
          ],
          jumps: [2],
          first_band: 1,
          bands: [
            [-9.6, -11.2, -11.9, -7.8, -9.0],
            [-1.2, -0.6, 0, -2.8, -1.9],
          ],
        },
      ],
    };
    const withBands = { ...JOB, job: { ...JOB.job, id: "j-b", name: "silicon bands", bands_options: [] } };
    installFakeBackend({ jobs: [withBands, JOB], bands });
    window.location.hash = "#/jobs/j-b";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "silicon bands" })).toBeTruthy();
    expect(screen.getByText("on the usual path of the lattice")).toBeTruthy();
    fireEvent.click(screen.getByRole("tab", { name: "Band structure" }));
    const plot = await screen.findByRole("img", { name: "Band structure: 2 bands along the path, energies in eV" });
    // one line for each band, broken where the path jumps; nothing but the eigenvalues given
    const lines = plot.querySelectorAll("path");
    expect(lines).toHaveLength(2);
    expect(lines[1]?.getAttribute("d")).toBe("M0.0,158.9L150.0,148.5L300.0,138.2M450.0,186.5L600.0,171.0");
    expect(screen.getByText("Γ")).toBeTruthy();
    expect(screen.getByText("X | K")).toBeTruthy();
    expect(screen.getByText(/2 bands at 5 k-points, bands 1 to 2\. Energies in eV, relative to the Fermi energy of the cycle \(0\.3923813137 Ry/)).toBeTruthy();
    expect(screen.queryByText(/The dots grow/)).toBeNull();

    // the same bands weighted by the p charge of atom 1: dots in eight sizes, none for a state without it
    cleanup();
    const [plain] = bands.spins;
    if (plain === undefined) throw new Error("no spin");
    const fat: BandStructure = {
      ...bands,
      weight: { atoms: [1], part: "p" },
      spins: [
        {
          ...plain,
          weights: [
            [0, 0.01, 0.1, 0.5, 0.26],
            [1, 0.9, 0.126, 0, 0.3],
          ],
        },
      ],
    };
    installFakeBackend({ jobs: [withBands, JOB], bands: fat });
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Band structure" }));
    const weighted = await screen.findByRole("img", { name: "Band structure: 2 bands along the path, energies in eV" });
    const dots = [...weighted.querySelectorAll("path.bands__weight")].map((path) => [path.getAttribute("stroke-width"), path.getAttribute("d")]);
    expect(dots).toEqual([
      ["3.75", "M300.0,343.7h0"],
      ["5.5", "M300.0,138.2h0"],
      ["7.25", "M600.0,293.6h0M600.0,171.0h0"],
      ["9", "M450.0,272.9h0"],
      ["16", "M0.0,158.9h0M150.0,148.5h0"],
    ]);
    expect(screen.getByText(/The dots grow with the p charge of atom 1 inside its sphere, in eight steps up to the whole state; the largest share here is 1\.000\./)).toBeTruthy();

    // with the irreducible representations of the states: the lines follow the symmetry (here the two bands
    // change places after the second k-point), none over the jump, and the names at the corners are listed
    cleanup();
    const named: BandStructure = {
      ...bands,
      spins: [
        {
          ...plain,
          links: [
            [0, 1],
            [1, 0],
            [null, null],
            [0, 1],
          ],
          symmetry: [
            { group: "D3d", labels: ["G1+", "G3-"] },
            { group: "Oh", labels: ["G1+", "G5+"] },
            { group: "D4h", labels: ["G1+", ""] },
            { group: "C2v", labels: ["G1", "G3"] },
            { group: "D2d", labels: ["G1", "G2"] },
          ],
        },
      ],
    };
    installFakeBackend({ jobs: [withBands, JOB], bands: named });
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Band structure" }));
    const followed = await screen.findByRole("img", { name: "Band structure: 2 bands along the path, energies in eV" });
    const segments = [...followed.querySelectorAll("path.bands__band")].map((path) => path.getAttribute("d"));
    expect(segments).toEqual([
      "M0.0,304.0L150.0,331.6M150.0,331.6L300.0,138.2M450.0,272.9L600.0,293.6",
      "M0.0,158.9L150.0,148.5M150.0,148.5L300.0,343.7M450.0,186.5L600.0,171.0",
    ]);
    expect(screen.getByText(/joined by straight lines that follow the irreducible representations of the states/)).toBeTruthy();
    expect(screen.getByText("Irreducible representations at the corners of the path")).toBeTruthy();
    expect(screen.getByRole("row", { name: "Γ Oh -11.20 G1+, -0.60 G5+" })).toBeTruthy();
    expect(screen.getByRole("row", { name: "X D4h -11.90 G1+, 0.00 –" })).toBeTruthy();
    // the image of a corner on a line that a crystal of lower symmetry needs keeps its mark
    expect(cornerName("GAMMA")).toBe("Γ");
    expect(cornerName("SIGMA''")).toBe("Σ''");
    expect(cornerName("M'")).toBe("M'");

    // a calculation for which none was asked has no such tab
    cleanup();
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Band structure" })).toBeNull();
  });

  it("draws the densities of states the engine wrote, one column at a time, spin down downwards", async () => {
    const column = (atom: number, part: "total" | "s", counted: number, density: number[]) => ({
      heading: atom === 0 ? "total-DOS" : `${atom}:${part}`,
      atom,
      name: atom === 0 ? null : "Fe",
      part,
      atoms_counted: counted,
      density,
    });
    const dos: DensityOfStates = {
      unit: "eV",
      density_unit: "states/eV per spin",
      fermi_energy_ry: 0.29928,
      k_points: 84,
      own_mesh: true,
      spins: [
        { spin: "up", energies: [-2, -1, 0, 1, 2], columns: [column(0, "total", 1, [0, 2, 4, 1, 0]), column(1, "total", 2, [0, 1, 2, 0.5, 0]), column(1, "s", 1, [0, 0.5, 0.25, 0, 0])] },
        { spin: "dn", energies: [-2, -1, 0, 1, 2], columns: [column(0, "total", 1, [0, 1, 2, 3, 0]), column(1, "total", 2, [0, 0.5, 1, 1.5, 0]), column(1, "s", 1, [0, 0.1, 0.2, 0, 0])] },
      ],
    };
    const withDos = { ...JOB, job: { ...JOB.job, id: "j-d", name: "iron dos", dos_options: [] } };
    installFakeBackend({ jobs: [withDos, JOB], dos });
    window.location.hash = "#/jobs/j-d";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "iron dos" })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Band structure" })).toBeNull();
    fireEvent.click(screen.getByRole("tab", { name: "Densities of states" }));
    const plot = await screen.findByRole("img", { name: "Density of states, Total: 5 energies from -2 to 2 eV" });
    // the axis runs from -4.2 to 4.2 (the largest value and a twentieth), 340 high and 600 wide
    const lines = plot.querySelectorAll("path");
    expect(lines).toHaveLength(2);
    expect(lines[0]?.getAttribute("d")).toBe("M0.0,170.0L150.0,89.0L300.0,8.1L450.0,129.5L600.0,170.0");
    expect(lines[1]?.getAttribute("d")).toBe("M0.0,170.0L150.0,210.5L300.0,251.0L450.0,291.4L600.0,170.0");
    const select = screen.getByLabelText("Density shown");
    expect(within(select).getByRole("option", { name: "Fe (atom 1): total of its 2 equivalent atoms" })).toBeTruthy();
    fireEvent.change(select, { target: { value: "2" } });
    const part = await screen.findByRole("img", { name: "Density of states, Fe (atom 1): s: 5 energies from -2 to 2 eV" });
    expect(part.querySelectorAll("path")[0]?.getAttribute("d")).toBe("M0.0,170.0L150.0,8.1L300.0,89.0L450.0,170.0L600.0,170.0");
    expect(screen.getByText(/in states\/eV per spin, against the energy in eV relative to the Fermi energy \(0\.29928 Ry/)).toBeTruthy();
    expect(screen.getByText(/Tetrahedron method on 84 inequivalent k-points \(a mesh for the densities of states alone\)/)).toBeTruthy();

    // every curve reaches what was asked for: nothing more to say
    expect(screen.queryByRole("note")).toBeNull();

    // a curve that ends early says where and why: here the one of spin up, on the mesh of the cycle
    cleanup();
    const cut = {
      ...dos,
      own_mesh: false,
      window: [-2, 2] as [number, number],
      spins: [{ ...dos.spins[0], spin: "up" as const, energies: [-2, -1.5, -1, -0.5], columns: [column(0, "total", 1, [0, 2, 4, 1])] }, { ...dos.spins[1], spin: "dn" as const, energies: [-2, -1, 0, 1, 2], columns: [column(0, "total", 1, [0, 1, 2, 3, 0])] }],
    };
    installFakeBackend({ jobs: [withDos], dos: cut });
    window.location.hash = "#/jobs/j-d";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Densities of states" }));
    const note = await screen.findByRole("note");
    expect(note.textContent).toContain("The curve of spin up ends at -0.50 eV, below the 2 eV asked for.");
    expect(note.textContent).toContain("ask for the densities of states again with k-points of their own");
    expect(note.textContent).not.toContain("spin down");

    // a calculation for which none were asked has no such tab
    cleanup();
    installFakeBackend({ jobs: [withDos, JOB], dos });
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Densities of states" })).toBeNull();
  });

  it("draws the optical spectra the engine wrote and says what they leave out", async () => {
    const component = (label: string, members: string[], scale: number): OpticalComponent => ({
      label,
      members,
      diagonal: true,
      epsilon_re: [12, 14, -4, 2, 1].map((value) => value * scale),
      epsilon_im: [0, 1, 4, 2, 0].map((value) => value * scale),
      conductivity: [0, 10, 40, 20, 0],
      static: 12.5 * scale,
      absorption: [0, 1, 2, 3, 4],
      loss: [0, 0.1, 0.2, 0.3, 0.4],
      refractive_index: [3.5, 3.7, 1, 1.5, 1],
      extinction: [0, 0.1, 2, 0.6, 0],
      reflectivity: [0.3, 0.33, 0.5, 0.1, 0],
    });
    const spectra: OpticalSpectra = {
      energies_ev: [1, 2, 3, 4, 5],
      components: [component("xx = yy", ["xx", "yy"], 1), component("zz", ["zz"], 0.5)],
      units: { energy: "eV", conductivity: "1/(Ohm cm)", absorption: "10^4/cm" },
      axes: "Cartesian, those of the matrix elements of optic",
      kpoints: 3000,
      irreducible_kpoints: 114,
      tetrahedra: 500,
      above_fermi_ry: 4,
      complete_up_to_ev: 54.4,
      transitions_up_to_ev: 60,
      broadening_ev: 0.1,
      shift_ev: 0,
      metal: false,
      intraband: false,
      gap_ev: 0.577,
      sum_rule_electrons: 7.1,
      valence_electrons: 8,
      approximation: "independent particles in the bands of the functional: no local fields, no excitons",
    };
    const withOptics = { ...JOB, job: { ...JOB.job, id: "j-o", name: "zno optics", optics_options: ["-numk", "3000"] } };
    installFakeBackend({ jobs: [withOptics, JOB], optics: spectra });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "zno optics" })).toBeTruthy();
    fireEvent.click(screen.getByRole("tab", { name: "Optical spectra" }));
    const plot = await screen.findByRole("img", { name: "Dielectric function, imaginary part, xx = yy, zz: 5 energies up to 5.00 eV" });
    // the axis runs from 0 to 4.2 (the largest value and a twentieth), 340 high; the energies from 0 to 5 eV, 600 wide
    const lines = plot.querySelectorAll("path");
    expect(lines).toHaveLength(2);
    expect(lines[0]?.getAttribute("d")).toBe("M120.0,340.0L240.0,259.0L360.0,16.2L480.0,178.1L600.0,340.0");
    expect(lines[1]?.getAttribute("d")).toBe("M120.0,340.0L240.0,299.5L360.0,178.1L480.0,259.0L600.0,340.0");
    expect(screen.getByText(/on 3000 k-points in the whole Brillouin zone \(114 inequivalent, tetrahedron method\), states up to 4 Ry above the Fermi energy/)).toBeTruthy();
    expect(screen.getByText(/Approximation: independent particles in the bands of the functional: no local fields, no excitons\./)).toBeTruthy();
    expect(screen.getByText("Static dielectric constant of the electrons, xx = yy").nextElementSibling?.textContent).toBe("12.500");
    expect(screen.getByText("Static dielectric constant of the electrons, zz").nextElementSibling?.textContent).toBe("6.250");
    expect(screen.getByText("Gap on this mesh").nextElementSibling?.textContent).toBe("0.577 eV");
    expect(screen.getByText("7.10 of 8 valence electrons")).toBeTruthy();
    expect(screen.queryByRole("note")).toBeNull();
    // another spectrum: the real part goes below zero, and the axis with it
    fireEvent.change(screen.getByLabelText("Spectrum shown"), { target: { value: "epsilon_re" } });
    const real = await screen.findByRole("img", { name: "Dielectric function, real part, xx = yy, zz: 5 energies up to 5.00 eV" });
    expect(real.querySelectorAll("path")[0]?.getAttribute("d")).toBe("M120.0,49.8L240.0,15.5L360.0,324.5L480.0,221.5L600.0,238.7");
    fireEvent.change(screen.getByLabelText("Spectrum shown"), { target: { value: "reflectivity" } });
    expect(await screen.findByRole("img", { name: "Reflectivity, xx = yy, zz: 5 energies up to 5.00 eV" })).toBeTruthy();
    // no off-diagonal component: nothing to choose
    expect(screen.queryByLabelText("Components")).toBeNull();

    // a metal: transitions between the bands only, and the page says so; no gap, no static constant
    cleanup();
    const metal = { ...spectra, metal: true, gap_ev: null, components: spectra.components.map((entry) => ({ ...entry, static: null })) };
    installFakeBackend({ jobs: [withOptics], optics: metal });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    const note = await screen.findByRole("note");
    expect(note.textContent).toContain("the Drude term of the electrons at the Fermi energy is not in them");
    expect(note.textContent).toContain("did not calculate the plasma frequency");
    expect(screen.queryByText("Gap on this mesh")).toBeNull();
    expect(screen.queryByText(/Static dielectric constant/)).toBeNull();

    // with the plasma frequency: it is shown, and the note says what the Drude term still needs
    cleanup();
    const known = { ...metal, components: metal.components.map((entry, index) => ({ ...entry, plasma_frequency_ev: index === 0 ? 7.046 : 6.5 })) };
    installFakeBackend({ jobs: [withOptics], optics: known });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    expect((await screen.findByRole("note")).textContent).toContain("Ask for the spectra again with a damping of the Drude term");
    expect(screen.getByText("Plasma frequency of the electrons at the Fermi energy, xx = yy").nextElementSibling?.textContent).toBe("7.05 eV");
    expect(screen.getByText("Plasma frequency of the electrons at the Fermi energy, zz").nextElementSibling?.textContent).toBe("6.50 eV");

    expect(screen.queryByText("Mesh of the plasma frequency")).toBeNull();
    expect(screen.getByText(/slowly for the static constant of a semiconductor and for the plasma frequency of a metal/)).toBeTruthy();

    // summed on the finer mesh of k.p: the mesh and how well its bands meet the neighbouring k-points are shown
    cleanup();
    const finer: PlasmaFrequencyMesh = {
      refinement: 9,
      divisions: [108, 108, 54],
      kpoints: 629856,
      irreducible_kpoints: 28756,
      fermi_ry: 0.22276,
      rms_difference_at_neighbours_ry: 0.00015,
      rms_difference_wanted_ry: 0.002,
      neighbours_met: true,
      largest_difference_at_neighbours_ry: 0.00069,
    };
    installFakeBackend({ jobs: [withOptics], optics: { ...known, plasma_frequency_mesh: finer } });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    expect((await screen.findByText("Mesh of the plasma frequency")).nextElementSibling?.textContent).toContain("629856 k-points (108 × 108 × 54)");
    expect(screen.getByText("Bands of k·p against the eigenvalues of the neighbouring k-points").nextElementSibling?.textContent).toBe("0.15 mRy (root mean square)");
    expect(screen.queryByRole("alert")).toBeNull();
    expect(screen.getByText(/The plasma frequency is summed on a finer mesh of its own/)).toBeTruthy();

    // too few k-points for k.p: said, with what to do
    cleanup();
    installFakeBackend({
      jobs: [withOptics],
      optics: { ...known, plasma_frequency_mesh: { ...finer, rms_difference_at_neighbours_ry: 0.0062, neighbours_met: false } },
    });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    expect((await screen.findByRole("alert")).textContent).toContain("more than the 2 mRy wanted");
    expect(screen.getByRole("alert").textContent).toContain("Ask for the spectra again with more k-points");
    expect(screen.queryByText("Mesh of the transitions")).toBeNull();

    // the transitions summed on a finer mesh of k.p too: its own facts, and its own warning
    cleanup();
    const wider: PlasmaFrequencyMesh = { ...finer, refinement: 3, divisions: [36, 36, 18], kpoints: 23328, irreducible_kpoints: 1270, rms_difference_at_neighbours_ry: 0.0025, rms_difference_wanted_ry: 0.007 };
    installFakeBackend({ jobs: [withOptics], optics: { ...known, plasma_frequency_mesh: finer, transitions_mesh: wider } });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    expect((await screen.findByText("Mesh of the transitions")).nextElementSibling?.textContent).toContain("23328 k-points (36 × 36 × 18), bands and matrix elements between the");
    expect(screen.getByText("Bands of k·p of the transitions against the eigenvalues of the neighbouring k-points").nextElementSibling?.textContent).toBe("2.50 mRy (root mean square)");
    expect(screen.getByText(/summed on a mesh of 23328 k-points with the bands between them from k·p/)).toBeTruthy();
    expect(screen.queryByRole("alert")).toBeNull();
    cleanup();
    installFakeBackend({
      jobs: [withOptics],
      optics: { ...known, plasma_frequency_mesh: finer, transitions_mesh: { ...wider, rms_difference_at_neighbours_ry: 0.0178, neighbours_met: false } },
    });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    expect((await screen.findByRole("alert")).textContent).toContain("On the finer mesh of the transitions");
    expect(screen.getByRole("alert").textContent).toContain("more than the 7 mRy wanted");

    // with the Drude term: the page says that the damping was given and is not a result
    cleanup();
    installFakeBackend({ jobs: [withOptics], optics: { ...known, intraband: true, drude_damping_ev: 0.1 } });
    window.location.hash = "#/jobs/j-o";
    render(<App />);
    fireEvent.click(await screen.findByRole("tab", { name: "Optical spectra" }));
    const added = await screen.findByRole("note");
    expect(added.textContent).toContain("the damping of 0.1 eV");
    expect(added.textContent).toContain("is not a result");
    expect(screen.getByText(/Drude term with the calculated plasma frequency and the damping 0\.1 eV that was given/)).toBeTruthy();

    // a calculation for which none were asked has no such tab
    cleanup();
    installFakeBackend({ jobs: [JOB], optics: spectra });
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Optical spectra" })).toBeNull();
  });

  it("asks for optical spectra of a calculation that has converged, and not without the number of k-points", async () => {
    const backend = installFakeBackend({ jobs: [JOB] });
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    fireEvent.click(screen.getByRole("button", { name: "Bands, densities of states, optical spectra" }));
    const dialog = within(await screen.findByRole("dialog"));
    expect(dialog.queryByLabelText(/k-points of the optical spectra/)).toBeNull();
    fireEvent.change(dialog.getByLabelText("Optical spectra"), { target: { value: "yes" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    expect(await dialog.findByText("The number of k-points is needed.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText(/k-points of the optical spectra/), { target: { value: "3000" } });
    fireEvent.change(dialog.getByLabelText("Broadening"), { target: { value: "7" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    expect(await dialog.findByText("The broadening must be a decimal number from 0 to 5.")).toBeTruthy();
    expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Broadening"), { target: { value: "0.05" } });
    fireEvent.change(dialog.getByLabelText("Shift of the transitions"), { target: { value: "0.8" } });
    // a shift and a Drude term exclude each other
    fireEvent.change(dialog.getByLabelText("Damping of the Drude term"), { target: { value: "0.1" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    expect(await dialog.findByText("A shift is for a crystal with a gap, a Drude term for a metal: give one of the two.")).toBeTruthy();
    expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Damping of the Drude term"), { target: { value: "" } });
    // the finer mesh of the transitions: a factor from 2 to 15
    fireEvent.change(dialog.getByLabelText("Finer mesh of the transitions"), { target: { value: "1" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    expect(await dialog.findByText("The factor of the finer mesh must be a whole number from 2 to 15.")).toBeTruthy();
    expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Finer mesh of the transitions"), { target: { value: "3" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    await waitFor(() => expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)).toHaveLength(1));
    expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)[0]?.body).toEqual({ optical_spectra: true, optics_kpoints: 3000, optics_broadening_ev: 0.05, optics_shift_ev: 0.8, optics_finer: 3 });
    expect(await screen.findByText("Optical spectra on their k-mesh")).toBeTruthy();
    expect(screen.getByRole("tab", { name: "Optical spectra" })).toBeTruthy();
  });

  it("asks for bands and densities of states of a calculation that has converged, and only of such a one", async () => {
    const open = { ...JOB, job: { ...JOB.job, id: "j-open", name: "not converged", exit_code: 1 }, can_continue: true, can_post_process: false, result: "not_converged" as const };
    const backend = installFakeBackend({ jobs: [JOB, open] });
    window.location.hash = "#/jobs/j-open";
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: "not converged" })).toBeTruthy();
    expect(screen.queryByRole("button", { name: "Bands, densities of states, optical spectra" })).toBeNull();

    cleanup();
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Densities of states" })).toBeNull();
    fireEvent.click(screen.getByRole("button", { name: "Bands, densities of states, optical spectra" }));
    const dialog = within(await screen.findByRole("dialog"));
    // nothing chosen: nothing is sent
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    expect(await dialog.findByText("Choose the band structure, the densities of states or the optical spectra.")).toBeTruthy();
    expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Band structure"), { target: { value: "yes" } });
    fireEvent.change(dialog.getByLabelText("Atom that weights the bands"), { target: { value: "1" } });
    fireEvent.change(dialog.getByLabelText("Part of its charge"), { target: { value: "p" } });
    fireEvent.change(dialog.getByLabelText("Densities of states"), { target: { value: "yes" } });
    fireEvent.change(dialog.getByLabelText("k-points for the densities of states"), { target: { value: "800" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start" }));
    await waitFor(() => expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)).toHaveLength(1));
    expect(backend.requests("POST", `/jobs/${JOB.job.id}/postprocess`)[0]?.body).toEqual({
      band_structure: true,
      band_weight_atom: 1,
      band_weight_part: "p",
      density_of_states: true,
      dos_kpoints: 800,
    });
    // the job runs once more, for that alone: its plots get their tabs, and there is no iteration to stop after
    expect(await screen.findByText("Band structure along the path")).toBeTruthy();
    expect(screen.getByRole("tab", { name: "Band structure" })).toBeTruthy();
    expect(screen.getByRole("tab", { name: "Densities of states" })).toBeTruthy();
    expect(screen.queryByRole("button", { name: "Stop after this iteration" })).toBeNull();
    expect(screen.queryByRole("button", { name: "Bands, densities of states, optical spectra" })).toBeNull();
    expect(screen.getByRole("button", { name: "Cancel" })).toBeTruthy();
    // the result of the cycle stays on the page
    expect(screen.getByText("Converged")).toBeTruthy();
  });

  it("says what is missing when the step asked for afterwards was not done", async () => {
    const refused = {
      ...JOB,
      job: { ...JOB.job, message: "after the calculation had ended, the band structure was not made: the band structure: there is no usual path for this lattice", post_runs: 1 },
    };
    installFakeBackend({ jobs: [refused] });
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("heading", { level: 1, name: JOB.job.name })).toBeTruthy();
    const notice = within(screen.getByRole("alert"));
    expect(notice.getByText("The calculation itself is as it was.")).toBeTruthy();
    expect(notice.getByText(/the band structure was not made: the band structure: there is no usual path for this lattice/)).toBeTruthy();
    expect(screen.getByRole("button", { name: "Bands, densities of states, optical spectra" })).toBeTruthy();
  });

  it("lists the calculations of a project on its page", async () => {
    installFakeBackend({ jobs: [JOB] });
    window.location.hash = "#/projects/p1";
    render(<App />);
    const row = within(await screen.findByRole("row", { name: /Fixture run/ }));
    expect(row.getByText("Converged after 2 iterations")).toBeTruthy();
  });
  it("sends a volume optimization with its series and shows the equation of state the engine fitted", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "eos" } });
    // the fields of the series belong to its kind of calculation
    expect(dialog.queryByLabelText("Number of volumes")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "volume" } });
    expect(dialog.getByLabelText<HTMLInputElement>("Range of the volume (± %)").value).toBe("10");
    // the third order needs four volumes; a range out of bounds and an empty field are not sent
    fireEvent.change(dialog.getByLabelText("Number of volumes"), { target: { value: "3" } });
    fireEvent.change(dialog.getByLabelText("Range of the volume (± %)"), { target: { value: "40" } });
    fireEvent.change(dialog.getByLabelText("Refinement runs at the fitted minimum"), { target: { value: "" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The number of volumes must be a whole number from 4 to 21.")).toBeTruthy();
    expect(dialog.getByText("The range must be between 0.5 and 30 per cent.")).toBeTruthy();
    expect(dialog.getByText("The number of refinements is needed.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    // the second order takes three
    fireEvent.change(dialog.getByLabelText("Birch–Murnaghan form"), { target: { value: "2" } });
    expect(dialog.queryByText(/The number of volumes must be/)).toBeNull();
    fireEvent.change(dialog.getByLabelText("Birch–Murnaghan form"), { target: { value: "3" } });
    fireEvent.change(dialog.getByLabelText("Number of volumes"), { target: { value: "5" } });
    fireEvent.change(dialog.getByLabelText("Range of the volume (± %)"), { target: { value: "6" } });
    fireEvent.change(dialog.getByLabelText("Refinement runs at the fitted minimum"), { target: { value: "2" } });
    fireEvent.change(dialog.getByLabelText("Reduction of the sphere radii (%)"), { target: { value: "4" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings).toMatchObject({
      radius_reduction: "4",
      volume_optimization: { range_percent: 6, points: 5, order: 3, refinements: 2, tolerance_percent: 0.1 },
    });
  });

  it("sends a cell shape optimization with its series of ratios", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "coa" } });
    expect(dialog.queryByLabelText("Number of ratios")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "shape" } });
    // its own fields, and none of the volume series
    expect(dialog.getByLabelText<HTMLInputElement>("Range of c/a (± %)").value).toBe("4");
    expect(dialog.queryByLabelText("Number of volumes")).toBeNull();
    expect(dialog.queryByLabelText("Birch–Murnaghan form")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Number of ratios"), { target: { value: "2" } });
    fireEvent.change(dialog.getByLabelText("Range of c/a (± %)"), { target: { value: "20" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The number of ratios must be a whole number from 3 to 21.")).toBeTruthy();
    expect(dialog.getByText("The range must be between 0.5 and 15 per cent.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Number of ratios"), { target: { value: "7" } });
    fireEvent.change(dialog.getByLabelText("Range of c/a (± %)"), { target: { value: "6" } });
    fireEvent.change(dialog.getByLabelText("Tolerance of c/a (%)"), { target: { value: "0.05" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings).toMatchObject({ shape_optimization: { range_percent: 6, points: 7, refinements: 1, tolerance_percent: 0.05 } });
    expect(sent.settings.volume_optimization).toBeUndefined();
    expect(sent.settings.position_optimization).toBeUndefined();
  });

  it("shows the polynomial the engine fitted to a series of ratios, and says when it has no minimum", async () => {
    const points = [
      { change_percent: -6, ratio: 1.526096, volume: 313.65738, energy: -801.33551039, difference: 0 },
      { change_percent: -3, ratio: 1.574802, volume: 313.6573, energy: -801.33636955, difference: 0 },
      { change_percent: 0, ratio: 1.623506, volume: 313.6573, energy: -801.33680769, difference: 0 },
      { change_percent: 3, ratio: 1.672211, volume: 313.65739, energy: -801.33630924, difference: 0 },
      { change_percent: 6, ratio: 1.720916, volume: 313.65738, energy: -801.33521254, difference: 0 },
    ];
    const shape: ShapeFit = {
      degree: 4,
      coefficients: [-801.33680769, -1.0e-5, 5.1e-5, 1.1e-6, -2.0e-7],
      change_percent: -0.0458,
      ratio: 1.622762,
      energy: -801.33680781,
      initial_ratio: 1.623506,
      residual: 0,
      largest_difference: 0,
      overdetermined: false,
      bracketed: true,
      lattice: [6.065827, 6.065827, 9.843391],
      lattice_angstrom: [3.209897, 3.209897, 5.208897],
      settled: true,
      tolerance_percent: 0.1,
      final: true,
      points,
      curve: [
        [-7.2, -801.3349],
        [-0.05, -801.33680781],
        [7.2, -801.3345],
      ],
    };
    const series: JobDetail = {
      ...JOB,
      job: { ...JOB.job, id: "j-coa", name: "coa", volume_options: ["-coa", "-6,-3,0,3,6"] },
      volumes: 5,
      volume_records: points.map((point, index) => ({
        state: "finished" as const,
        number: index + 1,
        of: 5,
        change_percent: point.change_percent,
        refinement: false,
        vary: "ratio" as const,
        ratio: point.ratio,
        volume: point.volume,
        energy: point.energy,
        energy_text: point.energy.toFixed(8),
      })),
      shape,
      iteration_records: JOB.iteration_records.map((record) => ({ ...record, volume: 1 })),
    };
    const flat: JobDetail = {
      ...series,
      job: { ...series.job, id: "j-flat", name: "flat" },
      shape: { ...shape, change_percent: null, ratio: null, energy: null, lattice: null, lattice_angstrom: null, bracketed: false, settled: false },
    };
    installFakeBackend({ jobs: [series, flat, JOB] });
    window.location.hash = "#/jobs/j-coa";
    render(<App />);
    const tab = await screen.findByRole("tab", { name: "Cell shape (c/a)" });
    expect(tab.getAttribute("aria-selected")).toBe("true");
    expect(screen.queryByRole("tab", { name: "Equation of state" })).toBeNull();
    expect(screen.getByRole("img", { name: /Total energy against the change of c\/a: 5 calculated ratios and the fitted polynomial with its minimum at c\/a 1\.62276/ })).toBeTruthy();
    expect(screen.getByText("1.622762, -0.046 % from c/a given (1.623506)")).toBeTruthy();
    expect(screen.getByText(/6\.06583, 6\.06583, 9\.84339 bohr/)).toBeTruthy();
    // five ratios for five coefficients: the page says that the differences say nothing
    expect(screen.getByText(/5 ratios for 5 coefficients: the curve passes through every point/)).toBeTruthy();
    const rows = within(screen.getByRole("table", { name: "Ratios of the series" })).getAllByRole("row");
    expect(rows).toHaveLength(6);
    expect(rows[1]?.textContent).toContain("1.526096");
    expect(rows[1]?.textContent).toContain("-801.33551039");
    expect(screen.getByRole("button", { name: "Export ratios and fit (CSV)" })).toBeTruthy();
    fireEvent.click(screen.getByRole("tab", { name: "Convergence" }));
    expect(within(screen.getByRole("table", { name: "SCF iterations" })).getByRole("columnheader", { name: "Ratio" })).toBeTruthy();
    cleanup();
    // a curve without a minimum: no numbers are shown for one
    window.location.hash = "#/jobs/j-flat";
    render(<App />);
    expect(await screen.findByText(/The fitted curve has no minimum between the ratios calculated/)).toBeTruthy();
    expect(screen.queryByText("c/a at the minimum")).toBeNull();
  });

  it("sends a volume and cell shape optimization as a grid, within the bounds of the harmonic surface", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "grid" } });
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "volume_shape" } });
    // both series, no form of the equation of state, and the number of cycles said
    expect(dialog.queryByLabelText("Birch–Murnaghan form")).toBeNull();
    expect(dialog.getByText(/^25 whole cycles, each from a new starting density/)).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("Number of volumes"), { target: { value: "11" } });
    fireEvent.change(dialog.getByLabelText("Range of the volume (± %)"), { target: { value: "20" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The number of volumes must be a whole number from 3 to 9.")).toBeTruthy();
    expect(dialog.getByText("On a grid the range must be between 0.5 and 15 per cent.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Number of volumes"), { target: { value: "3" } });
    fireEvent.change(dialog.getByLabelText("Range of the volume (± %)"), { target: { value: "4" } });
    fireEvent.change(dialog.getByLabelText("Number of ratios"), { target: { value: "3" } });
    expect(dialog.getByText(/^9 whole cycles/)).toBeTruthy();
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings.volume_optimization).toEqual({ range_percent: 4, points: 3, refinements: 1, tolerance_percent: 0.1 });
    expect(sent.settings.shape_optimization).toEqual({ range_percent: 4, points: 3, refinements: 1, tolerance_percent: 0.1 });
    expect(sent.settings.position_optimization).toBeUndefined();
    cleanup();
    // the same with the positions optimized at every point: the fields of both, and all three settings sent
    window.location.hash = "#/jobs";
    render(<App />);
    const [again] = await screen.findAllByRole("button", { name: "New calculation" });
    if (again === undefined) throw new Error("the button is missing");
    fireEvent.click(again);
    const second = within(await screen.findByRole("dialog"));
    fireEvent.change(second.getByLabelText("Name"), { target: { value: "grid relaxed" } });
    fireEvent.change(second.getByLabelText("Kind of calculation"), { target: { value: "volume_shape_positions" } });
    expect(second.getByText(/^25 optimizations of the positions, each from a new starting density/)).toBeTruthy();
    expect(second.getByText(/The positions are optimized at every point, each time from those given/)).toBeTruthy();
    expect(second.getByLabelText("Number of ratios")).toBeTruthy();
    expect(second.getByLabelText("Atoms held in place")).toBeTruthy();
    fireEvent.click(second.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(2));
    const relaxed = backend.requests("POST", "/jobs")[1]?.body as { settings: Record<string, unknown> };
    expect(relaxed.settings.volume_optimization).toBeDefined();
    expect(relaxed.settings.shape_optimization).toBeDefined();
    expect(relaxed.settings.position_optimization).toBeDefined();
  });

  it("shows the harmonic surface the engine fitted to a grid of volumes and ratios, and says when it has no minimum", async () => {
    const calculated: [number, number, number, number, number][] = [
      [-4, -4, 6.0649, 9.452544, -801.3358647],
      [-4, 0, 5.982932, 9.713324, -801.33660093],
      [-4, 4, 5.905223, 9.970649, -801.33569958],
      [0, -4, 6.147991, 9.582047, -801.33609178],
      [0, 0, 6.0649, 9.8464, -801.33680768],
      [0, 4, 5.986126, 10.10725, -801.33596186],
      [4, -4, 6.228895, 9.708141, -801.33527482],
      [4, 0, 6.14471, 9.975973, -801.33580027],
      [4, 4, 6.0649, 10.240256, -801.33503202],
    ];
    const points = calculated.map(([change, ratioChange, a, c, energy]) => ({
      change_percent: change,
      ratio_change_percent: ratioChange,
      lattice: [a, a, c] as [number, number, number],
      ratio: c / a,
      volume: 0.8660254 * a * a * c,
      energy,
      difference: 2.3e-5,
    }));
    const axis = [-4.8, -2.4, 0, 2.4, 4.8];
    const surface: SurfaceFit = {
      stationary_energy: -801.33683575,
      stationary_lattice: [6.047166, 6.047166, 9.790128],
      curvatures: [0.051178, 0.008636, 0.008808],
      eigenvalues: [0.0081845, 0.0516287],
      sigma: 5.29e-5,
      largest_difference: 9.06e-5,
      overdetermined: true,
      minimum: true,
      energy: -801.33683575,
      lattice: [6.047166, 6.047166, 9.790128],
      lattice_angstrom: [3.200023, 3.200023, 5.180712],
      volume: 310.043628,
      volume_angstrom3: 45.943725,
      ratio: 1.618961,
      change_percent: -1.1521,
      ratio_change_percent: -0.2799,
      bracketed: true,
      settled: false,
      tolerance_percent: 0.1,
      ratio_tolerance_percent: 0.1,
      final: true,
      points,
      grid: { changes_percent: axis, ratio_changes_percent: axis, energies: axis.map((ratio) => axis.map((volume) => -801.3368 + 1e-5 * (volume * volume + ratio * ratio))) },
    };
    const grid: JobDetail = {
      ...JOB,
      job: { ...JOB.job, id: "j-grid", name: "grid", volume_options: ["-volumes", "-4,0,4", "-coa", "-4,0,4"] },
      volumes: 9,
      volume_records: points.map((point, index) => ({
        state: "finished" as const,
        number: index + 1,
        of: 9,
        change_percent: point.change_percent,
        ratio_change_percent: point.ratio_change_percent,
        lattice: point.lattice,
        refinement: false,
        vary: "both" as const,
        ratio: point.ratio,
        volume: point.volume,
        energy: point.energy,
        energy_text: point.energy.toFixed(8),
      })),
      surface,
      iteration_records: JOB.iteration_records.map((record) => ({ ...record, volume: 1 })),
    };
    const saddle: JobDetail = {
      ...grid,
      job: { ...grid.job, id: "j-saddle", name: "saddle" },
      surface: { ...surface, minimum: false, eigenvalues: [-0.002, 0.05], energy: null, lattice: null, lattice_angstrom: null, volume: null, volume_angstrom3: null, ratio: null, change_percent: null, ratio_change_percent: null, bracketed: false },
    };
    installFakeBackend({ jobs: [grid, saddle, JOB] });
    window.location.hash = "#/jobs/j-grid";
    render(<App />);
    const tab = await screen.findByRole("tab", { name: "Volume and c/a" });
    expect(tab.getAttribute("aria-selected")).toBe("true");
    expect(screen.queryByRole("tab", { name: "Equation of state" })).toBeNull();
    expect(screen.queryByRole("tab", { name: "Cell shape (c/a)" })).toBeNull();
    expect(screen.getByRole("img", { name: /9 calculated points and the fitted harmonic surface with its minimum at 310\.044 cubic bohr and c\/a 1\.61896/ })).toBeTruthy();
    expect(screen.getByText("310.0436 bohr³ (45.9437 Å³), -1.15 % from the volume given")).toBeTruthy();
    expect(screen.getByText("1.618961, -0.28 % from c/a given")).toBeTruthy();
    expect(screen.getByText(/Sigma 5\.3e-5 Ry, largest difference 9\.1e-5 Ry, 9 points/)).toBeTruthy();
    // left at the last point of the grid, not at the minimum: said
    expect(screen.getByText(/The point calculated last is not the minimum of the surface within 0\.1 % of the volume and 0\.1 % of c\/a/)).toBeTruthy();
    const rows = within(screen.getByRole("table", { name: "Points of the grid" })).getAllByRole("row");
    expect(rows).toHaveLength(10);
    expect(rows[1]?.textContent).toContain("9.452544");
    expect(rows[1]?.textContent).toContain("-801.33586470");
    expect(screen.getByRole("button", { name: "Export points and fit (CSV)" })).toBeTruthy();
    fireEvent.click(screen.getByRole("tab", { name: "Convergence" }));
    expect(within(screen.getByRole("table", { name: "SCF iterations" })).getByRole("columnheader", { name: "Point" })).toBeTruthy();
    cleanup();
    // a saddle: no numbers of a minimum are shown
    window.location.hash = "#/jobs/j-saddle";
    render(<App />);
    expect(await screen.findByText(/The stationary point of the fitted surface is not a minimum/)).toBeTruthy();
    expect(screen.queryByText("c/a at the minimum")).toBeNull();
  });

  it("sends Hubbard U shell by shell, with no value assumed, and only for a spin-polarized calculation", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "nio" } });
    // the shells appear with the choice, and nothing is filled in for the user
    expect(dialog.queryByLabelText("U 1 (eV)")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Hubbard U (LDA+U)"), { target: { value: "yes" } });
    expect(dialog.getByLabelText<HTMLInputElement>("U 1 (eV)").value).toBe("");
    expect(dialog.getByLabelText<HTMLInputElement>("J 1 (eV)").value).toBe("");
    expect(dialog.getByLabelText<HTMLSelectElement>("Double counting").value).toBe("fll");
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Hubbard U needs a spin-polarized calculation: choose it under Magnetism.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("Magnetism"), { target: { value: "yes" } });
    expect(dialog.getByText("Shell 1: name the element (such as Ni) or the number of the atom.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("Atom 1"), { target: { value: "Ni" } });
    expect(dialog.getByText("Shell 1: U is needed. No value is assumed.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("U 1 (eV)"), { target: { value: "0.6" } });
    fireEvent.change(dialog.getByLabelText("J 1 (eV)"), { target: { value: "0.9" } });
    expect(dialog.getByText("Shell 1: J must be between 0 and U.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("U 1 (eV)"), { target: { value: "8" } });
    // a second shell, by the number of its atom; the same shell twice is refused
    fireEvent.click(dialog.getByRole("button", { name: "Add a shell" }));
    fireEvent.change(dialog.getByLabelText("Atom 2"), { target: { value: "ni" } });
    fireEvent.change(dialog.getByLabelText("U 2 (eV)"), { target: { value: "6.5" } });
    expect(dialog.getByText("The shell ni d is given twice.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("Atom 2"), { target: { value: "3" } });
    fireEvent.change(dialog.getByLabelText("Shell 2"), { target: { value: "f" } });
    // not with a fixed spin moment
    fireEvent.change(dialog.getByLabelText("Fixed spin moment (μB)"), { target: { value: "2" } });
    expect(dialog.getByText(/Hubbard U is not available yet with a fixed spin moment/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Fixed spin moment (μB)"), { target: { value: "" } });
    fireEvent.change(dialog.getByLabelText("Double counting"), { target: { value: "amf" } });
    // the positions can be optimized with it: the forces contain the term of the orbital potential
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "positions" } });
    expect(dialog.queryByText(/Hubbard U is not available yet/)).toBeNull();
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings.spin_polarized).toBe(true);
    expect(sent.settings.position_optimization).toBeTruthy();
    expect(sent.settings.hubbard).toEqual({
      double_counting: "amf",
      shells: [
        { element: "Ni", shell: "d", u_ev: 8, j_ev: 0.9 },
        { atom: 3, shell: "f", u_ev: 6.5, j_ev: 0 },
      ],
    });
  });

  it("sends a phonon calculation with its supercell, and not without Phonopy or with what it cannot go with", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "si phonons" } });
    expect(dialog.queryByLabelText("Cells along a")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "phonons" } });
    // the engine is asked whether Phonopy is there
    expect(await dialog.findByText(/Phonopy 4\.16\.0 found/)).toBeTruthy();
    expect(dialog.getByLabelText<HTMLInputElement>("Cells along a").value).toBe("2");
    expect(dialog.getByLabelText<HTMLInputElement>("Displacement (Å)").value).toBe("0.01");
    fireEvent.click(dialog.getByRole("button", { name: "2 × 2 × 1" }));
    expect(dialog.getByLabelText<HTMLInputElement>("Cells along c").value).toBe("1");
    fireEvent.change(dialog.getByLabelText("Cells along a"), { target: { value: "9" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The supercell is three whole numbers from 1 to 6.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("Cells along a"), { target: { value: "3" } });
    fireEvent.change(dialog.getByLabelText("Band structure"), { target: { value: "yes" } });
    expect(dialog.getByText(/A phonon calculation ends in a displaced supercell/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Band structure"), { target: { value: "no" } });
    // with Hubbard U the shells are named by element: an atom number means nothing in a displaced supercell
    fireEvent.change(dialog.getByLabelText("Magnetism"), { target: { value: "yes" } });
    fireEvent.change(dialog.getByLabelText("Hubbard U (LDA+U)"), { target: { value: "yes" } });
    fireEvent.change(dialog.getByLabelText("Atom 1"), { target: { value: "1" } });
    fireEvent.change(dialog.getByLabelText("U 1 (eV)"), { target: { value: "6" } });
    expect(dialog.getByText(/With phonons the shells of Hubbard U are named by element/)).toBeTruthy();
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Atom 1"), { target: { value: "Ni" } });
    expect(dialog.queryByText(/With phonons the shells of Hubbard U/)).toBeNull();
    fireEvent.change(dialog.getByLabelText("Qz"), { target: { value: "8" } });
    fireEvent.change(dialog.getByLabelText("Highest temperature (K)"), { target: { value: "600" } });
    // several displaced cells at the same time: a whole number from 1 to 16, sent only if it is more than one
    fireEvent.change(dialog.getByLabelText("Displaced cells at the same time"), { target: { value: "40" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText(/The number of cells at the same time must be/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Displaced cells at the same time"), { target: { value: "1" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings.hubbard).toEqual({ double_counting: "fll", shells: [{ element: "Ni", shell: "d", u_ev: 6, j_ev: 0 }] });
    expect(sent.settings.phonons).toEqual({ supercell: [3, 2, 1], displacement_angstrom: 0.01, q_mesh: [16, 16, 8], max_temperature: 600 });
  }, 20000);

  it("does not start a phonon calculation where Phonopy is not found, and says how to get it", async () => {
    const backend = installFakeBackend({ phonopy: { available: false, message: "Phonopy was not found (tried: python3). It is not part of WienX: install it." } });
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "si phonons" } });
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "phonons" } });
    expect(await dialog.findByText(/It is not part of WienX: install it\./)).toBeTruthy();
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Phonopy was not found on this machine, so a phonon calculation cannot run.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
  });

  it("shows the phonons of a calculation: dispersion, modes at the zone centre by symmetry only, and no spectrum", async () => {
    installFakeBackend({
      jobs: [
        {
          ...JOB,
          job: { ...JOB.job, id: "j-ph", name: "si phonons", phonon_options: ["-phonons", "2,2,2"] },
          can_post_process: false,
          displacements: 1,
          displacements_of: 1,
          phonopy: { version: "4.16.0", space_group: "Fd-3m", supercell: [2, 2, 2], atoms: 64, primitive_atoms: 2, displacements: 1, distance_angstrom: 0.01 },
          displacement_records: [
            { number: 1, of: 1, state: "finished", atom: 1, vector_angstrom: [0.01, 0, 0], space_group: "Cmm2", inequivalent_atoms: 5, energy: "-4640.56696813", largest_force_ev_angstrom: 0.13818, drift_ev_angstrom: 3.6e-6 },
          ],
        },
      ],
      phonons: PHONONS,
    });
    window.location.hash = "#/jobs/j-ph";
    render(<App />);
    // the page opens on the phonons
    expect(await screen.findByRole("img", { name: "Phonon dispersion: 2 branches along the path, frequencies in THz" })).toBeTruthy();
    expect(screen.getByText(/Phonopy 4\.16\.0: a supercell of 2 × 2 × 2 cells with 64 atoms/)).toBeTruthy();
    expect(screen.getByText("Cmm2")).toBeTruthy();
    const modes = within(screen.getByRole("table", { name: "Modes at the zone centre" }));
    expect(modes.getByText("T2g")).toBeTruthy();
    expect(modes.getByText("15.450")).toBeTruthy();
    expect(modes.getAllByText("allowed")).toHaveLength(1);
    expect(screen.getByText(/This is not an infrared or Raman spectrum: no intensities are calculated/)).toBeTruthy();
    expect(screen.queryByRole("table", { name: "Infrared intensities of the modes at the zone centre" })).toBeNull();
    expect(screen.queryByRole("alert")).toBeNull();
    // other units are a conversion of the same numbers
    fireEvent.change(screen.getByLabelText("Unit of the frequencies"), { target: { value: "cm-1" } });
    expect(modes.getByText("515.4")).toBeTruthy();
    // no bands or densities of states are offered for a displaced supercell
    expect(screen.queryByRole("button", { name: "Bands, densities of states, optical spectra" })).toBeNull();
  });

  it("marks imaginary phonon frequencies as an instability", async () => {
    installFakeBackend({
      jobs: [{ ...JOB, job: { ...JOB.job, id: "j-ph", name: "unstable", phonon_options: ["-phonons", "2,2,2"] }, can_post_process: false }],
      phonons: { ...PHONONS, imaginary: true, lowest: -2.5 },
    });
    window.location.hash = "#/jobs/j-ph";
    render(<App />);
    const alert = await screen.findByRole("alert");
    expect(alert.textContent).toContain("Imaginary frequencies.");
    expect(alert.textContent).toContain("-2.500 THz");
    expect(alert.textContent).toContain("dynamical instability");
  });

  it("asks for Born effective charges with a k-mesh, and for the splitting only with a dielectric constant that is given", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "gaas phonons" } });
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "phonons" } });
    expect(await dialog.findByText(/Phonopy 4\.16\.0 found/)).toBeTruthy();
    expect(dialog.queryByLabelText("K1")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Born effective charges"), { target: { value: "yes" } });
    // nothing is assumed: neither a mesh nor a dielectric constant
    expect(dialog.getByLabelText<HTMLInputElement>("K1").value).toBe("");
    expect(dialog.getByLabelText<HTMLInputElement>("Dielectric constant of the electrons (ε∞)").value).toBe("");
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The k-mesh of the Berry phases needs all three numbers.")).toBeTruthy();
    for (const label of ["K1", "K2", "K3"]) fireEvent.change(dialog.getByLabelText(label), { target: { value: "4" } });
    fireEvent.change(dialog.getByLabelText("Dielectric constant of the electrons (ε∞)"), { target: { value: "10.9, 11" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText(/The dielectric constant is one number, the three of the diagonal or the nine/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Dielectric constant of the electrons (ε∞)"), { target: { value: "10.9" } });
    // Raman activities: their k-points are not assumed either, the finer mesh is a factor from 2 to 15
    expect(dialog.queryByLabelText(/k-points of the Raman activities/)).toBeNull();
    fireEvent.change(dialog.getByLabelText("Raman activities"), { target: { value: "yes" } });
    expect(dialog.getByLabelText<HTMLInputElement>(/k-points of the Raman activities/).value).toBe("");
    fireEvent.change(dialog.getByLabelText("Finer mesh of the Raman activities"), { target: { value: "20" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The number of k-points is needed.")).toBeTruthy();
    expect(dialog.getByText("The factor of the finer mesh must be a whole number from 2 to 15.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText(/k-points of the Raman activities/), { target: { value: "500" } });
    fireEvent.change(dialog.getByLabelText("Finer mesh of the Raman activities"), { target: { value: "3" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: { phonons: Record<string, unknown> } };
    expect(sent.settings.phonons.born_charges).toEqual({ k_mesh: [4, 4, 4], dielectric: [10.9] });
    expect(sent.settings.phonons.raman).toEqual({ k_points: 500, above_fermi_ry: 4, finer: 3 });
  });

  it("asks for a calculated dielectric tensor with its k-points, which are not assumed", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "gaas phonons" } });
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "phonons" } });
    expect(await dialog.findByText(/Phonopy 4\.16\.0 found/)).toBeTruthy();
    expect(dialog.queryByLabelText("Dielectric tensor of the electrons")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Born effective charges"), { target: { value: "yes" } });
    for (const label of ["K1", "K2", "K3"]) fireEvent.change(dialog.getByLabelText(label), { target: { value: "4" } });
    expect(dialog.queryByLabelText(/k-points of the dielectric tensor/)).toBeNull();
    fireEvent.change(dialog.getByLabelText("Dielectric tensor of the electrons"), { target: { value: "calculated" } });
    // the given value is not asked for any more, and the approximation is named
    expect(dialog.queryByLabelText("Dielectric constant of the electrons (ε∞)")).toBeNull();
    expect(dialog.getByText(/leaves out local fields and excitons/)).toBeTruthy();
    expect(dialog.getByLabelText<HTMLInputElement>(/k-points of the dielectric tensor/).value).toBe("");
    expect(dialog.getByLabelText<HTMLInputElement>(/States of the dielectric tensor up to/).value).toBe("4");
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The number of k-points is needed.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText(/k-points of the dielectric tensor/), { target: { value: "5" } });
    expect(await dialog.findByText("The number of k-points must be between 10 and 1000000.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText(/k-points of the dielectric tensor/), { target: { value: "8000" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: { phonons: Record<string, unknown> } };
    expect(sent.settings.phonons.born_charges).toEqual({ k_mesh: [4, 4, 4], dielectric_calculated: { k_points: 8000, above_fermi_ry: 4 } });
  });

  it("shows Born effective charges with their sum rule, and the longitudinal modes only where a dielectric constant was given", async () => {
    const charges = {
      mesh: [4, 4, 4] as [number, number, number],
      cells: 4,
      atoms: [
        { atom: 1, name: "Ga", inequivalent_atom: 1, position: [0, 0, 0], charge: [[2.21, 0, 0], [0, 2.21, 0], [0, 0, 2.21]] },
        { atom: 2, name: "As", inequivalent_atom: 2, position: [0.25, 0.25, 0.25], charge: [[-2.19, 0, 0], [0, -2.19, 0], [0, 0, -2.19]] },
      ],
      independent_atoms: [1, 2],
      sum_rule: { mean: [[0.01, 0, 0], [0, 0.01, 0], [0, 0, 0.01]], largest: 0.01 },
      largest_phase_change: 0.02,
    };
    const job = { ...JOB, job: { ...JOB.job, id: "j-ph", name: "gaas", phonon_options: ["-phonons", "2,2,2", "-born", "4,4,4"] }, can_post_process: false };
    installFakeBackend({ jobs: [job], phonons: { ...PHONONS, born_charges: charges, dielectric: null, lo_to: null } });
    window.location.hash = "#/jobs/j-ph";
    const first = render(<App />);
    const table = within(await screen.findByRole("table", { name: "Born effective charges" }));
    expect(table.getByText("1 Ga")).toBeTruthy();
    expect(table.getAllByText("-2.190")).toHaveLength(3);
    expect(screen.getByText(/their mean is at most/).textContent).toContain("0.0100");
    expect(screen.getByText(/No dielectric constant of the electrons was given, so the frequencies are without the LO–TO splitting/)).toBeTruthy();
    expect(screen.queryByRole("table", { name: "Frequencies at the zone centre by direction" })).toBeNull();
    first.unmount();
    installFakeBackend({
      jobs: [job],
      phonons: {
        ...PHONONS,
        born_charges: charges,
        dielectric: [[10.9, 0, 0], [0, 10.9, 0], [0, 0, 10.9]],
        lo_to: { sum_rule_removed: charges.sum_rule.mean, limits: [{ towards: "x", direction: [0, 0.5, 0.5], frequencies: [0, 0, 0, 7.9, 7.9, 8.6] }] },
      },
    });
    const second = render(<App />);
    const limits = within(await screen.findByRole("table", { name: "Frequencies at the zone centre by direction" }));
    expect(limits.getByText(/8\.600/)).toBeTruthy();
    expect(screen.getByText(/that tensor was not calculated here/).textContent).toContain("that was given (diagonal 10.9, 10.9, 10.9)");
    second.unmount();
    // a calculated tensor is shown with what it was made from and what it leaves out
    installFakeBackend({
      jobs: [job],
      phonons: {
        ...PHONONS,
        born_charges: charges,
        dielectric: [[13.038, 0, 0], [0, 13.038, 0], [0, 0, 13.038]],
        dielectric_given: false,
        dielectric_calculated: {
          tensor: [[13.038, 0, 0], [0, 13.038, 0], [0, 0, 13.038]],
          axes: "Cartesian, those of the vectors given to Phonopy",
          kpoints: 3000,
          irreducible_kpoints: 104,
          tetrahedra: 389,
          above_fermi_ry: 3,
          transitions_up_to_ry: 5.58,
          gap_ry: 0.0386,
          sum_rule_electrons: 10.699,
          valence_electrons: 28,
          approximation: "independent particles in the bands of the functional: no local fields, no excitons",
        },
        lo_to: { sum_rule_removed: charges.sum_rule.mean, limits: [{ towards: "x", direction: [0, 0.5, 0.5], frequencies: [0, 0, 0, 8.2, 8.2, 8.8] }] },
      },
    });
    const withCalculated = render(<App />);
    const made = (await screen.findByText(/it is the tensor of independent particles/)).textContent;
    expect(made).toContain("that was calculated (diagonal 13.038, 13.038, 13.038)");
    expect(made).toContain("from 3000 k-points in the zone (104 irreducible) and the states up to 3 Ry above the Fermi energy, with a gap of 0.0386 Ry");
    expect(made).toContain("counts 10.7 of 28 valence electrons");
    expect(made).toContain("Local fields and excitons are left out");
    withCalculated.unmount();
    // infrared intensities come with the charges: lines of degenerate modes, the silent one with zero
    const diagonal = (x: number, z: number) => [[x, 0, 0], [0, x, 0], [0, 0, z]];
    const infrared = {
      units: "e^2/amu",
      modes: [],
      lines: [
        { modes: [0, 1, 2], acoustic: true, frequency: 0, intensity: 0, strength: diagonal(0, 0) },
        { modes: [3], acoustic: false, frequency: 7.5, intensity: 0, strength: diagonal(0, 0) },
        { modes: [4], acoustic: false, frequency: 11.04, intensity: 0.7366, strength: diagonal(0, 0.7366) },
        { modes: [5, 6], acoustic: false, frequency: 12.02, intensity: 1.3923, strength: diagonal(0.6962, 0) },
      ],
      sum_rule_removed: charges.sum_rule.mean,
    };
    const sets = [{ modes: [5, 6], frequency: 12.02, label: "E1", acoustic: false, infrared: true, raman: true, intensity: 1.3923 }];
    const gamma = { frequencies: [0, 0, 0, 7.5, 11.04, 12.02, 12.02], point_group: "6mm", sets, infrared };
    installFakeBackend({ jobs: [job], phonons: { ...PHONONS, born_charges: charges, dielectric: null, lo_to: null, intensities: { infrared: true, raman: false }, gamma } });
    const third = render(<App />);
    const intensities = within(await screen.findByRole("table", { name: "Infrared intensities of the modes at the zone centre" }));
    expect(intensities.getAllByRole("row")).toHaveLength(4);
    expect(intensities.getByText("6–7")).toBeTruthy();
    expect(intensities.getByText("E1")).toBeTruthy();
    expect(intensities.getByText("1.3923")).toBeTruthy();
    expect(intensities.getByText("52.9 %")).toBeTruthy();
    expect(intensities.getByText("0.0 %")).toBeTruthy();
    expect(screen.getByText(/Infrared intensities are given below; Raman activities were not asked for/)).toBeTruthy();
    expect(screen.queryByRole("table", { name: "Raman activities of the modes at the zone centre" })).toBeNull();
    expect(screen.getByText(/needs the dielectric constant of the electrons, which was not given/)).toBeTruthy();
    third.unmount();
    installFakeBackend({
      jobs: [job],
      phonons: {
        ...PHONONS,
        born_charges: charges,
        intensities: { infrared: true, raman: false },
        gamma: { ...gamma, infrared: { ...infrared, dielectric_of_the_lattice: diagonal(4.48, 5.62), static_dielectric: diagonal(8.18, 9.37) } },
      },
    });
    const fourth = render(<App />);
    expect((await screen.findByText(/Static dielectric constant along x, y, z/)).textContent).toContain("8.18, 8.18, 9.37, of which the vibrations add 4.48, 4.48, 5.62");
    fourth.unmount();

    // with Raman activities: a table of lines, what they were made from, and a warning if k.p was too coarse
    const squares = (xx: number, zz: number, xy: number, xz: number) => [[xx, xy, xz], [xy, xx, xz], [xz, xz, zz]];
    const line = { mean_squared: 0, anisotropy_squared: 0, depolarization: 0.75 };
    const raman = {
      units: "angstrom^4/amu",
      tensor_units: "angstrom^2/sqrt(amu)",
      modes: [],
      lines: [
        { ...line, modes: [0, 1, 2], acoustic: true, frequency: 0, activity: 0, squares: squares(0, 0, 0, 0) },
        { ...line, modes: [3], acoustic: false, frequency: 7.5, activity: 0, depolarization: null, squares: squares(0, 0, 0, 0) },
        { ...line, modes: [4], acoustic: false, frequency: 11.04, activity: 12.5, depolarization: 0.123, squares: squares(0.21, 0.83, 0, 0) },
        { ...line, modes: [5, 6], acoustic: false, frequency: 12.02, activity: 25, squares: squares(0, 0, 0, 1.7857) },
      ],
      sum_rule_removed: [],
    };
    const mesh: PlasmaFrequencyMesh = { refinement: 3, divisions: [24, 24, 12], kpoints: 6912, irreducible_kpoints: 427, fermi_ry: 0.3, rms_difference_at_neighbours_ry: 0.0024, rms_difference_wanted_ry: 0.007, neighbours_met: true, largest_difference_at_neighbours_ry: 0.02 };
    const derivatives = { kpoints: 300, above_fermi_ry: 3, finer: 3, transitions_mesh: mesh, cells: 6, atoms: [], sum_rule: { mean: [], largest: 0.0123, largest_derivative: 4.56 }, largest_change_of_dielectric: 0.01, smallest_gap_ry: 0.06, approximation: "" };
    installFakeBackend({ jobs: [job], phonons: { ...PHONONS, born_charges: charges, raman: derivatives, intensities: { infrared: true, raman: true }, gamma: { ...gamma, raman } } });
    const fifth = render(<App />);
    const activities = within(await screen.findByRole("table", { name: "Raman activities of the modes at the zone centre" }));
    expect(activities.getAllByRole("row")).toHaveLength(4);
    expect(activities.getByText("25.000")).toBeTruthy();
    expect(activities.getByText("50.0 %")).toBeTruthy();
    expect(activities.getByText("0.123")).toBeTruthy();
    expect(activities.getByText("0.210, 0.210, 0.830; 0.000, 0.000, 0.000")).toBeTruthy();
    expect(screen.getByText("Infrared intensities and Raman activities are given below.", { exact: false })).toBeTruthy();
    expect(screen.getByText(/Made from 6 displaced unit cells with 300 k-points, the transitions summed on 6912 k-points by k·p, states up to 3 Ry; the derivatives of all atoms add up to 1\.2e-2 Å² at most \(largest single one 4\.56 Å²\)/)).toBeTruthy();
    expect(screen.queryByText(/the Raman activities are less sure than they could be/)).toBeNull();
    fifth.unmount();
    // the spectra: drawn by the engine from the lines, with a width that is chosen (5 cm⁻¹ to begin with)
    const drawing = installFakeBackend({ jobs: [job], phonons: { ...PHONONS, born_charges: charges, raman: derivatives, intensities: { infrared: true, raman: true }, gamma: { ...gamma, raman } } });
    const sixth = render(<App />);
    expect(await screen.findByRole("img", { name: "Infrared spectrum: 1 lines of width 5.0 cm⁻¹" })).toBeTruthy();
    expect(screen.getByRole("img", { name: "Raman spectrum: 1 lines of width 5.0 cm⁻¹" })).toBeTruthy();
    expect(screen.getByText(/Raman activity \(Å⁴\/amu per THz\)/)).toBeTruthy();
    expect(screen.getByText(/The width is chosen, not calculated/)).toBeTruthy();
    const askedFirst = drawing.requests("POST", "/jobs/j-ph/phonons/spectra");
    expect(askedFirst).toHaveLength(1);
    expect((askedFirst[0]?.body as { width_thz: number }).width_thz).toBeCloseTo(5 / 33.3564095198152, 12);
    expect(screen.queryByLabelText(/^Temperature/)).toBeNull();
    // a width that is none is not sent; with the light of the experiment the Stokes intensities are asked for
    fireEvent.change(screen.getByLabelText(/Width of the lines/), { target: { value: "0" } });
    expect(screen.getByText("A width from 0.05 to 1000 cm⁻¹.")).toBeTruthy();
    expect(screen.getByRole<HTMLButtonElement>("button", { name: "Draw" }).disabled).toBe(true);
    fireEvent.change(screen.getByLabelText(/Width of the lines/), { target: { value: "10" } });
    fireEvent.change(screen.getByLabelText(/Light of the Raman experiment/), { target: { value: "532" } });
    expect(screen.getByLabelText<HTMLInputElement>(/^Temperature/).value).toBe("300");
    fireEvent.click(screen.getByRole("button", { name: "Draw" }));
    expect(await screen.findByText(/Intensity of the Stokes lines for light of 532 nm at 300 K/)).toBeTruthy();
    const askedSecond = drawing.requests("POST", "/jobs/j-ph/phonons/spectra")[1]?.body as { width_thz: number; laser_nm: number; temperature_k: number };
    expect(askedSecond.width_thz).toBeCloseTo(10 / 33.3564095198152, 12);
    expect([askedSecond.laser_nm, askedSecond.temperature_k]).toEqual([532, 300]);
    expect(screen.getByRole("img", { name: "Raman spectrum: 1 lines of width 10.0 cm⁻¹" })).toBeTruthy();
    sixth.unmount();
    installFakeBackend({
      jobs: [job],
      phonons: { ...PHONONS, born_charges: false, raman: { ...derivatives, transitions_mesh: { ...mesh, rms_difference_at_neighbours_ry: 0.011, neighbours_met: false } }, intensities: { infrared: false, raman: true }, gamma: { frequencies: gamma.frequencies, point_group: "6mm", sets, raman } },
    });
    render(<App />);
    expect((await screen.findByText(/the Raman activities are less sure than they could be/)).textContent).toContain("more than the 7 mRy wanted");
    expect(screen.getByText(/Raman activities are given below; infrared intensities need Born effective charges/)).toBeTruthy();
  });

  it("tells the Hubbard U of a calculation on its page in words", async () => {
    installFakeBackend({
      jobs: [{ ...JOB, job: { ...JOB.job, id: "j-u", name: "nio", hubbard_options: ["-hubbard", "Ni:d:8:0.95;3:f:6.5:0", "-dc", "amf"] } }],
    });
    window.location.hash = "#/jobs/j-u";
    render(<App />);
    expect(await screen.findByText("Ni d: U = 8 eV, J = 0.95 eV; atom 3 f: U = 6.5 eV, J = 0 eV (double counting: around the mean field)")).toBeTruthy();
  });

  it("sends a position optimization with its threshold in eV/Å and what is held in place", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "relax" } });
    // the fields belong to the kinds that optimize positions
    expect(dialog.queryByLabelText("Force threshold (eV/Å)")).toBeNull();
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "positions" } });
    expect(dialog.getByLabelText<HTMLInputElement>("Force threshold (eV/Å)").value).toBe("0.05");
    expect(dialog.queryByLabelText("Number of volumes")).toBeNull();
    // values out of range, half a layer and a list that is no list are not sent
    fireEvent.change(dialog.getByLabelText("Force threshold (eV/Å)"), { target: { value: "5" } });
    fireEvent.change(dialog.getByLabelText("Largest step of an atom (bohr)"), { target: { value: "2" } });
    fireEvent.change(dialog.getByLabelText("Atoms held in place"), { target: { value: "1;2" } });
    fireEvent.change(dialog.getByLabelText("From z"), { target: { value: "0.5" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("The force threshold must be between 0.001 and 1 eV/Å.")).toBeTruthy();
    expect(dialog.getByText("The largest step must be between 0.01 and 1 bohr.")).toBeTruthy();
    expect(dialog.getByText("The atoms held in place are whole numbers from 1 with commas, such as 1,3.")).toBeTruthy();
    expect(dialog.getByText("Give both bounds of the layer, or none.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("To z"), { target: { value: "0.2" } });
    expect(dialog.getByText("The layer lies between 0 and 1 in z, the lower bound first.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Force threshold (eV/Å)"), { target: { value: "0.01" } });
    fireEvent.change(dialog.getByLabelText("Largest step of an atom (bohr)"), { target: { value: "0.1" } });
    fireEvent.change(dialog.getByLabelText("Atoms held in place"), { target: { value: "1, 3" } });
    fireEvent.change(dialog.getByLabelText("From z"), { target: { value: "0" } });
    fireEvent.change(dialog.getByLabelText("To z"), { target: { value: "0.25" } });
    fireEvent.change(dialog.getByLabelText("Method"), { target: { value: "lbfgs" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings.position_optimization).toEqual({
      method: "lbfgs",
      force_threshold_ev_angstrom: 0.01,
      max_steps: 40,
      max_displacement_bohr: 0.1,
      fixed_atoms: [1, 3],
      fixed_layer: [0, 0.25],
    });
    expect(sent.settings.volume_optimization).toBeUndefined();
  });

  it("sends both optimizations for the combined kind and refuses positions with a fixed spin moment", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "both" } });
    fireEvent.change(dialog.getByLabelText("Kind of calculation"), { target: { value: "volume_positions" } });
    // one field for the sphere radii, in the part of the volumes
    expect(dialog.getAllByLabelText("Reduction of the sphere radii (%)")).toHaveLength(1);
    fireEvent.change(dialog.getByLabelText("Magnetism"), { target: { value: "yes" } });
    fireEvent.change(dialog.getByLabelText("Fixed spin moment (μB)"), { target: { value: "2" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText(/The positions are not optimized yet with a fixed spin moment/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.change(dialog.getByLabelText("Fixed spin moment (μB)"), { target: { value: "" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings).toMatchObject({
      volume_optimization: { range_percent: 10, points: 5 },
      position_optimization: { method: "bfgs", force_threshold_ev_angstrom: 0.05, max_steps: 40, max_displacement_bohr: 0.2 },
    });
  });

  it("shows the force history, the geometries and the last positions on the page of a position optimization", async () => {
    const geometry = (number: number, energy: number, force: number, displacement: number, converged: boolean): GeometryRecord => ({
      state: "finished",
      number,
      of: 40,
      displacement,
      energy,
      energy_text: energy.toFixed(8),
      largest_force: force,
      largest_force_ev_angstrom: force * 0.025711034,
      converged,
    });
    const relaxed: JobDetail = {
      ...JOB,
      job: { ...JOB.job, id: "j-pos", name: "relax", position_options: ["-positions", "bfgs", "-fmax", "1.0000", "-fix", "2"] },
      geometries: 3,
      geometry_records: [geometry(1, -4778.18738151, 124.731654, 0, false), geometry(2, -4778.20697832, 12.362994, 0.2, false), geometry(3, -4778.20727761, 0.206359, 0.0224, true)],
      relaxation: {
        converged: true,
        geometries: 3,
        method: "bfgs",
        threshold: 1,
        threshold_ev_angstrom: 0.025711034,
        largest_force: 0.206359,
        largest_force_ev_angstrom: 0.005306,
        energy: -4778.20727761,
        energy_change: -0.0198961,
        fixed: [2],
        positions: [
          [0.13983648, 0.13983648, 0.13983648],
          [0.9, 0.9, 0.9],
        ],
      },
      iteration_records: JOB.iteration_records.map((record, index) => ({ ...record, geometry: 1, largest_force: 100, total_forces: index > 0, force_converged: index > 0 ? true : null })),
    };
    installFakeBackend({ jobs: [relaxed, JOB] });
    window.location.hash = "#/jobs/j-pos";
    render(<App />);
    // an optimization opens on its geometries
    const tab = await screen.findByRole("tab", { name: "Position optimization" });
    expect(tab.getAttribute("aria-selected")).toBe("true");
    expect(screen.getByRole("img", { name: /Largest force per geometry, logarithmic scale: 3 geometries, the last at 0\.0053 eV\/Å, threshold 0\.0257 eV\/Å/ })).toBeTruthy();
    expect(screen.getByText("The forces are below the threshold: the positions are optimized.")).toBeTruthy();
    expect(screen.getByText("BFGS")).toBeTruthy();
    expect(screen.getByText("0.0257 eV/Å (1.000 mRy/bohr)")).toBeTruthy();
    expect(screen.getByText("0.0053 eV/Å (0.206 mRy/bohr)")).toBeTruthy();
    expect(screen.getByText("19.896 mRy")).toBeTruthy();
    const rows = within(screen.getByRole("table", { name: "Geometries of the optimization" })).getAllByRole("row");
    expect(rows).toHaveLength(4);
    expect(rows[1]?.textContent).toContain("-4778.18738151");
    expect(rows[1]?.textContent).toContain("3.2070");
    expect(rows[3]?.textContent).toContain("forces below the threshold");
    const atoms = within(screen.getByRole("table", { name: "Atomic positions of the last geometry" })).getAllByRole("row");
    expect(atoms).toHaveLength(3);
    expect(atoms[1]?.textContent).toContain("0.13983648");
    expect(screen.getByRole("button", { name: "Export geometries (CSV)" })).toBeTruthy();
    // the iterations say which geometry they belong to, and which forces are only partial
    fireEvent.click(screen.getByRole("tab", { name: "Convergence" }));
    const iterations = within(screen.getByRole("table", { name: "SCF iterations" }));
    expect(iterations.getByRole("columnheader", { name: "Geometry" })).toBeTruthy();
    expect(iterations.getByRole("columnheader", { name: "Largest force (eV/Å)" })).toBeTruthy();
    expect(iterations.getByText("2.5711 (partial)")).toBeTruthy();
    // an atom is held: the forces are taken as they are, and no mean force is named
    expect(screen.queryByText("Mean force on all atoms, not followed")).toBeNull();
    cleanup();
    // no atom held in a polar crystal: the mean force the engine took off is shown, not hidden
    const polar: JobDetail = {
      ...relaxed,
      job: { ...relaxed.job, id: "j-polar", name: "polar", position_options: ["-positions", "bfgs", "-fmax", "0.2000"] },
      geometry_records: relaxed.geometry_records?.map((record) => ({ ...record, net_force: [0, 0, 0.2336] as [number, number, number], net_force_size: 0.2336, net_force_large: true })),
      relaxation: relaxed.relaxation == null ? null : { ...relaxed.relaxation, fixed: [], threshold: 0.2, threshold_ev_angstrom: 0.0051422068, net_force: [0, 0, 0.2336], net_force_size: 0.2336, net_force_large: true },
    };
    // the same with a mean force the engine did not find large: it is shown, without the warning
    const small: JobDetail = {
      ...polar,
      job: { ...polar.job, id: "j-small", name: "small" },
      geometry_records: polar.geometry_records?.map((record) => ({ ...record, net_force_large: false })),
    };
    installFakeBackend({ jobs: [polar, small, JOB] });
    window.location.hash = "#/jobs/j-polar";
    render(<App />);
    expect(await screen.findByText("Mean force on all atoms, not followed")).toBeTruthy();
    expect(screen.getByText("0.000, 0.000, 0.234 mRy/bohr")).toBeTruthy();
    // the engine found it larger than the threshold: said, with both numbers
    expect(screen.getByText(/The mean force on all atoms \(0\.234 mRy\/bohr\) is larger than the threshold \(0\.200 mRy\/bohr\)/)).toBeTruthy();
    cleanup();
    window.location.hash = "#/jobs/j-small";
    render(<App />);
    expect(await screen.findByText("Mean force on all atoms, not followed")).toBeTruthy();
    expect(screen.queryByText(/is larger than the threshold/)).toBeNull();
    cleanup();
    // another calculation has no such tab and no force columns
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("tab", { name: "Convergence" })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Position optimization" })).toBeNull();
    expect(screen.queryByRole("columnheader", { name: "Largest force (eV/Å)" })).toBeNull();
  });

  it("shows the volumes, the fitted curve and its parameters on the page of a volume optimization", async () => {
    const points = [
      { change_percent: -3, volume: 262.10253, energy: -1160.1362312, difference: -1.2e-7, pressure_gpa: 5.41 },
      { change_percent: 0, volume: 270.20882, energy: -1160.13834589, difference: 1.7e-7, pressure_gpa: 2.29 },
      { change_percent: 3, volume: 278.31512, energy: -1160.13884466, difference: -1e-7, pressure_gpa: -0.43 },
      { change_percent: 6, volume: 286.42138, energy: -1160.1379302, difference: 3e-8, pressure_gpa: -2.82 },
    ];
    const eos: EquationOfState = {
      order: 3,
      volume: 276.9573,
      volume_angstrom3: 41.0409,
      energy: -1160.138865,
      bulk_modulus_gpa: 89.4862,
      derivative: 3.5448,
      residual: 1.2e-7,
      largest_difference: 1.7e-7,
      bracketed: true,
      change_percent: 2.4975,
      lattice: [10.34725, 10.34725, 10.34725],
      lattice_angstrom: [5.47553, 5.47553, 5.47553],
      settled: false,
      tolerance_percent: 0.1,
      final: true,
      points,
      curve: [
        [259.67, -1160.1353],
        [270.2, -1160.13834],
        [276.96, -1160.138865],
        [288.85, -1160.1374],
      ],
    };
    const series: JobDetail = {
      ...JOB,
      job: { ...JOB.job, id: "j-eos", name: "eos", volume_options: ["-volumes", "-3,0,3,6", "-eos", "3"] },
      volumes: 4,
      volume_records: [
        ...points.map((point, index) => ({ state: "finished" as const, number: index + 1, of: 4, change_percent: point.change_percent, refinement: false, volume: point.volume, energy: point.energy, energy_text: point.energy.toFixed(8) })),
        { state: "started" as const, number: 5, of: 4, change_percent: 2.5, refinement: true },
      ],
      eos,
      iteration_records: JOB.iteration_records.map((record) => ({ ...record, volume: 1 })),
    };
    installFakeBackend({ jobs: [series, JOB] });
    window.location.hash = "#/jobs/j-eos";
    render(<App />);
    // a series opens on its equation of state
    const tab = await screen.findByRole("tab", { name: "Equation of state" });
    expect(tab.getAttribute("aria-selected")).toBe("true");
    expect(screen.getByRole("img", { name: /Total energy against volume: 4 calculated volumes and the fitted Birch-Murnaghan curve with its minimum at 276\.957 cubic bohr/ })).toBeTruthy();
    expect(screen.getByText(/^276\.9573 bohr³ \(41\.0409 Å³\), \+2\.50 % from the volume given$/)).toBeTruthy();
    expect(screen.getByText("89.49 GPa")).toBeTruthy();
    expect(screen.getByText("3.545")).toBeTruthy();
    expect(screen.getByText(/10\.34725, 10\.34725, 10\.34725 bohr \(5\.47553, 5\.47553, 5\.47553 Å\)/)).toBeTruthy();
    // the last volume is not the minimum within the tolerance: said, not hidden
    expect(screen.getByText(/The volume calculated last is not the minimum of the fit within 0\.1 %/)).toBeTruthy();
    const rows = within(screen.getByRole("table", { name: "Volumes of the series" })).getAllByRole("row");
    expect(rows).toHaveLength(6);
    expect(rows[1]?.textContent).toContain("-1160.13623120");
    expect(rows[1]?.textContent).toContain("converged");
    expect(rows[5]?.textContent).toContain("begun");
    expect(screen.getByRole("button", { name: "Export volumes and fit (CSV)" })).toBeTruthy();
    // the iterations say which volume they belong to
    fireEvent.click(screen.getByRole("tab", { name: "Convergence" }));
    expect(within(screen.getByRole("table", { name: "SCF iterations" })).getByRole("columnheader", { name: "Volume" })).toBeTruthy();
    cleanup();
    // another calculation has no such tab
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    expect(await screen.findByRole("tab", { name: "Convergence" })).toBeTruthy();
    expect(screen.queryByRole("tab", { name: "Equation of state" })).toBeNull();
  });

  it("takes the k-mesh by its divisions and shows the count of the engine", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "slab" } });
    const count = dialog.getByRole("button", { name: "Count k-points" });
    expect(count.hasAttribute("disabled")).toBe(true);

    // two of three divisions, or divisions beside a number of k-points, are not sent
    fireEvent.change(dialog.getByLabelText("Kx"), { target: { value: "12" } });
    fireEvent.change(dialog.getByLabelText("Ky"), { target: { value: "12" } });
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Give all three of Kx, Ky and Kz, or none.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("Kz"), { target: { value: "1" } });
    fireEvent.change(dialog.getByLabelText("k-points in the whole Brillouin zone"), { target: { value: "200" } });
    expect(await dialog.findByText("Give either the number of k-points or Kx, Ky, Kz, not both.")).toBeTruthy();
    fireEvent.change(dialog.getByLabelText("k-points in the whole Brillouin zone"), { target: { value: "" } });
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);

    // the count is the engine's, for the whole zone and the irreducible wedge
    fireEvent.change(dialog.getByLabelText("Position of the mesh"), { target: { value: "centre" } });
    fireEvent.click(count);
    expect(await dialog.findByText(/^12 × 12 × 1 = 144 k-points in the whole Brillouin zone, 29 in the irreducible wedge \(contains Γ; lattice F, 2 atoms in the cell\)\.$/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs/kmesh")[0]?.body).toMatchObject({ project_id: PROJECT.id, settings: { kmesh: [12, 12, 1], kmesh_shift: false } });
    // a count belongs to the choices it was made for; what the engine refuses is shown in its words
    fireEvent.change(dialog.getByLabelText("Ky"), { target: { value: "6" } });
    expect(dialog.queryByText(/144 k-points/)).toBeNull();
    fireEvent.click(count);
    expect(await dialog.findByText(/the lattice needs equal divisions along reciprocal vectors 1 and 2, got 12 and 6/)).toBeTruthy();

    // a preset fills the three fields; the calculation is sent with them
    fireEvent.click(dialog.getByRole("button", { name: "3D bulk" }));
    expect(dialog.getByLabelText<HTMLInputElement>("Kz").value).toBe("8");
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings).toMatchObject({ kmesh: [8, 8, 8], kmesh_shift: false });
    expect("kpoints" in sent.settings).toBe(false);
  }, 20000);

  it("shows what nn found for the spheres a calculation ran with", async () => {
    const spheres = {
      factor: 3,
      valid: true,
      lattice: "F",
      overlaps: [],
      warnings: ["the largest sphere (2.60 bohr) is more than 2 times the smallest (1.20)"],
      atoms: [
        { atom: 1, name: "Na", element: "Na", atomic_number: 11, multiplicity: 4, rmt: 2.6, estimate: null, by_hand: true, nearest: { atom: 2, name: "Cl", distance: 5.329, sum_of_radii: 3.8, gap: 1.529 }, coordination: 6, neighbours: [{ atom: 2, name: "Cl", distance: 5.329, count: 6 }], status: "valid", messages: [] },
        { atom: 2, name: "Cl", element: "Cl", atomic_number: 17, multiplicity: 4, rmt: 1.2, estimate: null, by_hand: false, nearest: { atom: 1, name: "Na", distance: 5.329, sum_of_radii: 3.8, gap: 1.529 }, coordination: 6, neighbours: [{ atom: 1, name: "Na", distance: 5.329, count: 6 }], status: "valid", messages: [] },
      ],
    } as const;
    installFakeBackend({ jobs: [{ ...JOB, spheres: spheres as unknown as NonNullable<JobDetail["spheres"]> }] });
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = `#/jobs/${JOB.job.id}`;
    render(<App />);
    const table = within(await screen.findByRole("table", { name: "Nearest neighbours" }));
    expect(screen.getByText(/The spheres this calculation ran with, as its initialisation checked them with nn .* \(neighbours up to 3 × the nearest\s+distance\)/)).toBeTruthy();
    expect(table.getAllByText("by hand")).toHaveLength(1);
    expect(table.getAllByText("1.5290")).toHaveLength(2);
    expect(table.getByText("6 × Cl at 5.329")).toBeTruthy();
    expect(screen.getByText(/the largest sphere \(2\.60 bohr\) is more than 2 times the smallest/)).toBeTruthy();
  }, 20000);

  it("starts another calculation with the settings and the struct file of one that exists", async () => {
    const settings = {
      precision: 2,
      functional: "LDA",
      kmesh: [6, 6, 4],
      kmesh_shift: false,
      rkmax: "7.5",
      broadening: "0.005",
      energy_limit: "0.00001",
      charge_limit: "0.001",
      max_iterations: 60,
      spin_polarized: true,
      moments: "ud",
      hubbard: { double_counting: "amf", shells: [{ element: "Ni", shell: "d", u_ev: 8, j_ev: 0.95 }, { atom: 2, shell: "f", u_ev: 5, j_ev: 0 }] },
      band_structure: true,
      band_path: "GAMMA 0 0 0, X 1/2 0 0",
      band_weight_atom: 1,
      band_weight_part: "d",
      density_of_states: true,
      dos_kpoints: 2000,
      optical_spectra: true,
      optics_kpoints: 5000,
      optics_broadening_ev: 0.2,
      set_radii: true,
      radius_reduction: "4",
      volume_optimization: { range_percent: 8, points: 7, order: 2, refinements: 2, tolerance_percent: 0.2 },
      position_optimization: { method: "lbfgs", force_threshold_ev_angstrom: 0.02, max_steps: 30, max_displacement_bohr: 0.1, fixed_atoms: [1, 3], fixed_layer: [0, 0.25] },
      find_symmetry: true,
      symmetry_tolerance: "0.0002",
    } as const;
    const rich = { ...JOB, job: { ...JOB.job, id: "j-rich", name: "rich", from_structure: false, settings: settings as unknown as CalculationSettings } };
    const backend = installFakeBackend({ jobs: [rich, JOB] });
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs/j-rich";
    render(<App />);
    fireEvent.click(await screen.findByRole("button", { name: "New calculation with these settings" }));
    const dialog = within(await screen.findByRole("dialog"));
    expect(dialog.getByText(/The fields are filled with the settings of “rich” and the struct file it was given\./)).toBeTruthy();
    // what was asked for then is in the fields now
    expect(dialog.getByLabelText<HTMLInputElement>("Name").value).toBe("rich (again)");
    expect(dialog.getByText(/rich\.struct \(/)).toBeTruthy();
    expect(dialog.getByLabelText<HTMLSelectElement>("Symmetry").value).toBe("find4");
    expect(dialog.getByLabelText<HTMLSelectElement>("Precision of the initialisation").value).toBe("2");
    expect(dialog.getByLabelText<HTMLInputElement>("Kz").value).toBe("4");
    expect(dialog.getByLabelText<HTMLInputElement>("Starting moments").value).toBe("ud");
    expect(dialog.getByLabelText<HTMLInputElement>("Energy convergence (Ry)").value).toBe("0.00001");
    expect(dialog.getByLabelText<HTMLInputElement>("Reduction of the sphere radii (%)").value).toBe("4");
    // sent unchanged, it asks for the same again, with the file that was given then
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { name: string; struct_file: string; settings: unknown };
    expect(sent.settings).toEqual(settings);
    expect([sent.name, sent.struct_file]).toEqual(["rich (again)", "given struct\n"]);
    expect(backend.requests("GET", "/jobs/j-rich/files/case.struct_given")).toHaveLength(1);
  }, 30000);

  it("keeps radii given by hand when a calculation is started again from its settings, and has them checked again", async () => {
    const settings = {
      precision: 1,
      functional: "PBE",
      kpoints: 100,
      energy_limit: "0.0001",
      max_iterations: 40,
      radii: [{ atom: 1, element: "Na", radius: "2.4" }, { atom: 2, element: "Cl", radius: "2.6" }],
      nn_factor: "3",
      phonons: {
        supercell: [2, 2, 2],
        displacement_angstrom: 0.02,
        q_mesh: [8, 8, 8],
        max_temperature: 500,
        cells_at_once: 3,
        born_charges: { k_mesh: [4, 4, 4], dielectric: [11.7] },
        raman: { k_points: 512, above_fermi_ry: 3, finer: 5 },
      },
    } as const;
    const before = { ...JOB, job: { ...JOB.job, id: "j-radii", name: "salt", from_structure: true, settings: settings as unknown as CalculationSettings } };
    const backend = installFakeBackend({ jobs: [before] });
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs/j-radii";
    render(<App />);
    fireEvent.click(await screen.findByRole("button", { name: "New calculation with these settings" }));
    const dialog = within(await screen.findByRole("dialog"));
    expect(backend.requests("GET", "/jobs/j-radii/files")).toHaveLength(0);
    expect(dialog.getByLabelText<HTMLInputElement>("Enable manual RMT configuration").checked).toBe(true);
    expect(dialog.getByLabelText<HTMLInputElement>("Enable X nn").checked).toBe(true);
    expect(dialog.getByLabelText<HTMLInputElement>("Nearest-neighbour distance factor (f)").value).toBe("3");
    // the radii are those of the calculation before, for the atoms the engine lists now
    fireEvent.click(dialog.getByRole("button", { name: "Read the atoms of the structure" }));
    await dialog.findByRole("table", { name: "Sphere radii" });
    expect(dialog.getByLabelText<HTMLInputElement>("RMT of atom 1 (Na)").value).toBe("2.4");
    expect(dialog.getByLabelText<HTMLInputElement>("RMT of atom 2 (Cl)").value).toBe("2.6");
    expect(dialog.queryByText(/other ones than those the radii were typed for/)).toBeNull();
    // they were valid for that calculation; for this one nn is asked again
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Run X nn for these radii first: the spheres are checked before the calculation starts.")).toBeTruthy();
    fireEvent.click(dialog.getByRole("button", { name: "Run X nn" }));
    await dialog.findByRole("table", { name: "Nearest neighbours" });
    fireEvent.click(dialog.getByRole("button", { name: "Accept RMT settings and continue" }));
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { struct_file?: string; settings: unknown };
    expect(sent.settings).toEqual(settings);
    expect(sent.struct_file).toBeUndefined();
  }, 30000);

  it("takes sphere radii by hand, has them checked by nn and starts only with radii that were accepted", async () => {
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/jobs";
    render(<App />);
    expect(await screen.findByText("No calculations yet")).toBeTruthy();
    const [open] = screen.getAllByRole("button", { name: "New calculation" });
    if (open === undefined) throw new Error("the button is missing");
    fireEvent.click(open);
    const dialog = within(await screen.findByRole("dialog"));
    fireEvent.change(dialog.getByLabelText("Name"), { target: { value: "radii" } });

    // the section stands before the choice of the symmetry
    const section = dialog.getByText("RMT / X nn Parameters");
    expect(section.compareDocumentPosition(dialog.getByLabelText("Symmetry")) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    // without it nothing about spheres is asked or sent
    expect(backend.requests("POST", "/jobs/spheres")).toHaveLength(0);

    // the atoms and their automatic radii are the engine's
    fireEvent.click(dialog.getByLabelText("Enable manual RMT configuration"));
    const radii = within(await dialog.findByRole("table", { name: "Sphere radii" }));
    expect(backend.requests("POST", "/jobs/spheres")[0]?.body).toMatchObject({ project_id: PROJECT.id, settings: {} });
    expect(radii.getAllByRole("row")).toHaveLength(3);
    expect(radii.getByText("11")).toBeTruthy();
    expect(radii.getAllByText("bohr (a.u.)")).toHaveLength(2);
    const sodium = dialog.getByLabelText<HTMLInputElement>("RMT of atom 1 (Na)");
    const chlorine = dialog.getByLabelText<HTMLInputElement>("RMT of atom 2 (Cl)");
    expect([sodium.value, chlorine.value]).toEqual(["2.5", "2.5"]);
    expect(radii.getAllByText("Not checked")).toHaveLength(2);

    // what is typed is checked as it is typed; a wrong number cannot be sent to nn
    fireEvent.change(sodium, { target: { value: "abc" } });
    expect(radii.getByText("Invalid")).toBeTruthy();
    expect(radii.getByText("Not a number.")).toBeTruthy();
    const run = dialog.getByRole("button", { name: "Run X nn" });
    expect(run.hasAttribute("disabled")).toBe(true);
    fireEvent.change(sodium, { target: { value: "7" } });
    expect(radii.getByText("Must be between 0.3 and 5 bohr.")).toBeTruthy();
    fireEvent.change(sodium, { target: { value: "1.5" } });
    expect(radii.getByText("Warning")).toBeTruthy();
    expect(radii.getByText(/Much smaller than the 2\.50 bohr that setrmt would choose/)).toBeTruthy();

    // a start without the check is refused, and says why
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Run X nn for these radii first: the spheres are checked before the calculation starts.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);

    // overlapping spheres: nn names the pair, nothing is changed, nothing can be accepted
    fireEvent.change(sodium, { target: { value: "2.9" } });
    fireEvent.click(run);
    expect(await dialog.findByText(/The spheres of atom 1 \(Na\) and atom 2 \(Cl\) overlap by 0\.0710 bohr/)).toBeTruthy();
    expect(backend.requests("POST", "/jobs/spheres")[1]?.body).toMatchObject({
      settings: { radii: [{ atom: 1, element: "Na", radius: "2.9" }, { atom: 2, element: "Cl", radius: "2.5" }] },
    });
    expect(sodium.value).toBe("2.9");
    expect(radii.getAllByText("Invalid")).toHaveLength(2);
    const accept = dialog.getByRole("button", { name: "Accept RMT settings and continue" });
    expect(accept.hasAttribute("disabled")).toBe(true);
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Spheres overlap: change the radii and run X nn again.")).toBeTruthy();

    // one radius for all sites of an element, unless that is switched off; the automatic values come back on request
    fireEvent.click(dialog.getByRole("button", { name: "Restore automatic values" }));
    expect([sodium.value, chlorine.value]).toEqual(["2.5", "2.5"]);
    fireEvent.change(sodium, { target: { value: "2.6" } });
    fireEvent.change(chlorine, { target: { value: "2.7" } });
    // a check belongs to the radii it was made for
    expect(dialog.getByText("The radii, the factor or the structure changed since nn was run.")).toBeTruthy();
    expect(dialog.queryByRole("table", { name: "Nearest neighbours" })).toBeNull();

    // nn with a factor of the user's: neighbours, distances, coordination, and its output
    fireEvent.click(dialog.getByLabelText("Enable X nn"));
    const factor = dialog.getByLabelText("Nearest-neighbour distance factor (f)");
    fireEvent.change(factor, { target: { value: "20" } });
    expect(dialog.getByText("The factor must be a number from 1 to 10.")).toBeTruthy();
    expect(run.hasAttribute("disabled")).toBe(true);
    fireEvent.change(factor, { target: { value: "3" } });
    fireEvent.click(run);
    const neighbours = within(await dialog.findByRole("table", { name: "Nearest neighbours" }));
    expect(dialog.getByText("No spheres overlap (x nn (factor 3)).")).toBeTruthy();
    expect(neighbours.getAllByText("5.3290")).toHaveLength(2);
    expect(neighbours.getAllByText("5.3000")).toHaveLength(2);
    expect(neighbours.getAllByText("0.0290")).toHaveLength(2);
    expect(neighbours.getByText("6 × Cl at 5.329")).toBeTruthy();
    expect(radii.getAllByText("Valid")).toHaveLength(2);
    expect(dialog.queryByLabelText("Output of X nn")).toBeNull();
    fireEvent.click(dialog.getByRole("button", { name: "View X nn output" }));
    expect(dialog.getByLabelText("Output of X nn").textContent).toContain("RMT(  1)=2.60000 AND RMT(  2)=2.70000");

    // valid radii still have to be accepted
    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    expect(await dialog.findByText("Accept the radii that X nn found valid to go on.")).toBeTruthy();
    expect(backend.requests("POST", "/jobs")).toHaveLength(0);
    fireEvent.click(dialog.getByRole("button", { name: "Accept RMT settings and continue" }));
    expect(dialog.getByText(/^Accepted: the calculation starts with these radii/)).toBeTruthy();

    // another symmetry choice gives other atoms: radii typed for the old ones are not carried over in silence
    fireEvent.change(dialog.getByLabelText("Symmetry"), { target: { value: "find4" } });
    expect(dialog.queryByRole("table", { name: "Sphere radii" })).toBeNull();
    fireEvent.click(dialog.getByRole("button", { name: "Read the atoms of the structure" }));
    expect(await dialog.findByText(/The atoms of the structure are other ones than those the radii were typed for/)).toBeTruthy();
    expect(dialog.getByLabelText<HTMLInputElement>("RMT of atom 3 (Cl 2)").value).toBe("2.5");
    // back to the first structure: its atoms are read again, and the radii are typed for them
    fireEvent.change(dialog.getByLabelText("Symmetry"), { target: { value: "find" } });
    fireEvent.click(dialog.getByRole("button", { name: "Read the atoms of the structure" }));
    await dialog.findByRole("table", { name: "Sphere radii" });
    await waitFor(() => expect(dialog.queryByLabelText("RMT of atom 3 (Cl 2)")).toBeNull());
    fireEvent.change(dialog.getByLabelText("RMT of atom 1 (Na)"), { target: { value: "2.6" } });
    fireEvent.click(dialog.getByLabelText("Same radius for all sites of an element"));
    fireEvent.change(dialog.getByLabelText("RMT of atom 2 (Cl)"), { target: { value: "2.7" } });
    fireEvent.click(dialog.getByRole("button", { name: "Run X nn" }));
    await dialog.findByRole("table", { name: "Nearest neighbours" });
    fireEvent.click(dialog.getByRole("button", { name: "Accept RMT settings and continue" }));

    fireEvent.click(dialog.getByRole("button", { name: "Start calculation" }));
    await waitFor(() => expect(backend.requests("POST", "/jobs")).toHaveLength(1));
    const sent = backend.requests("POST", "/jobs")[0]?.body as { settings: Record<string, unknown> };
    expect(sent.settings).toMatchObject({
      radii: [{ atom: 1, element: "Na", radius: "2.6" }, { atom: 2, element: "Cl", radius: "2.7" }],
      nn_factor: "3",
    });
    // the radii stay with the calculation and are shown with it
    expect(await screen.findByText("atom 1 (Na) 2.6 bohr, atom 2 (Cl) 2.7 bohr")).toBeTruthy();
    expect(screen.getByText("spheres checked before the symmetry was set up, neighbours up to 3 × the nearest distance")).toBeTruthy();
  }, 30000);

  it("selects several atoms and layers, deletes them after a confirmation, and adds vacuum", async () => {
    vi.spyOn(console, "error").mockImplementation(() => undefined);
    vi.spyOn(HTMLCanvasElement.prototype, "getContext").mockReturnValue(null);
    const backend = installFakeBackend();
    window.localStorage.setItem("wienx.currentProject", PROJECT.id);
    window.location.hash = "#/structure";
    render(<App />);
    const bar = within(await screen.findByRole("toolbar", { name: "Selection" }, { timeout: 5000 }));
    expect(bar.getByText("Nothing selected (2 atoms)")).toBeTruthy();
    expect(bar.getByRole("button", { name: "Delete selected" }).hasAttribute("disabled")).toBe(true);

    // Ctrl+click in the list adds to the selection; the layers come from the backend.
    const tree = within(screen.getByLabelText("Structure tree"));
    fireEvent.click(tree.getByText("Na1"));
    fireEvent.click(tree.getByText("Cl1"), { ctrlKey: true });
    await waitFor(() => expect(backend.requests("POST", "/structures/layers").length).toBeGreaterThan(0));
    expect(backend.requests("POST", "/structures/layers")[0]?.body).toMatchObject({ axis: 2, tolerance: 0.3 });
    expect(await bar.findByText("2 atoms selected in 2 layers of 2 along c")).toBeTruthy();
    expect(screen.getByText("2 of 2 atoms")).toBeTruthy();

    // Invert and select all work on the whole structure; Ctrl+click on a selected atom takes it out.
    fireEvent.click(bar.getByRole("button", { name: "Invert" }));
    expect(bar.getByText("Nothing selected (2 atoms)")).toBeTruthy();
    fireEvent.keyDown(window, { key: "a", ctrlKey: true });
    expect(await bar.findByText("2 atoms selected in 2 layers of 2 along c")).toBeTruthy();
    fireEvent.click(tree.getByText("Na1"), { ctrlKey: true });
    expect(await bar.findByText("1 atom selected in 1 layer of 2 along c")).toBeTruthy();

    // A whole layer from the list of layers, added with Ctrl.
    const layers = within(screen.getByRole("list", { name: "Layers along c" }));
    fireEvent.click(layers.getByText("Na"), { ctrlKey: true });
    expect(await bar.findByText("2 atoms selected in 2 layers of 2 along c")).toBeTruthy();
    fireEvent.click(layers.getByText("Na"), { ctrlKey: true });
    expect(await bar.findByText("1 atom selected in 1 layer of 2 along c")).toBeTruthy();

    // Deleting asks first and names atoms and layers; cancelling changes nothing.
    fireEvent.click(bar.getByRole("button", { name: "Delete selected" }));
    const dialog = within(await screen.findByRole("dialog", { name: "Delete the atom?" }));
    expect(dialog.getByText(/1 of 2 atoms will be removed.*1 of the 2 layers along c, 1 of which is removed whole/)).toBeTruthy();
    fireEvent.click(dialog.getByRole("button", { name: "Cancel" }));
    expect(backend.requests("POST", "/structures/edit")).toHaveLength(0);
    fireEvent.keyDown(window, { key: "Delete" });
    fireEvent.click(within(await screen.findByRole("dialog", { name: "Delete the atom?" })).getByRole("button", { name: "Delete atom" }));
    await waitFor(() => expect(backend.requests("POST", "/structures/edit")).toHaveLength(1));
    expect(backend.requests("POST", "/structures/edit")[0]?.body).toMatchObject({ operation: { type: "remove_sites", indices: [1] } });
    expect(await bar.findByText("Nothing selected (1 atom)")).toBeTruthy();

    // One step back brings the atom back.
    fireEvent.click(screen.getByRole("button", { name: "Undo" }));
    expect(await bar.findByText("Nothing selected (2 atoms)")).toBeTruthy();

    // Vacuum: three thicknesses, a preset, and one request to the backend.
    fireEvent.click(screen.getByRole("button", { name: "Slab / 2D" }));
    expect(screen.getByLabelText<HTMLInputElement>("Vacuum Z (along c) (Å)").value).toBe("15");
    fireEvent.change(screen.getByLabelText("Vacuum X (along a) (Å)"), { target: { value: "2.5" } });
    fireEvent.click(screen.getByRole("button", { name: "Add vacuum" }));
    await waitFor(() => expect(backend.requests("POST", "/structures/edit")).toHaveLength(2));
    expect(backend.requests("POST", "/structures/edit")[1]?.body).toMatchObject({
      operation: { type: "add_vacuum", thickness: [2.5, 0, 15], centre: true },
    });
  }, 20000);
});
