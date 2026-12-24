// @vitest-environment jsdom
import { cleanup, fireEvent, render, screen, waitFor, within } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import { App } from "./App";
import { PROJECT, SETTINGS, installFakeBackend } from "./test/fakeBackend";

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
    expect(screen.getByText("No calculation engine available yet")).toBeTruthy();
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
    expect(within(dialog).getByText(/does/).textContent).toContain("calculation engine");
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
  });
});
