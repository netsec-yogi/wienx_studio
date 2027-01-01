// End-to-end test of WienX Studio: a real wienx-server on a fresh data folder, the built interface,
// a headless Chromium. Every step asserts on what the page shows or on what the backend stored.
//
// usage: WIENX_E2E_BROWSER=/path/to/chromium-or-headless_shell node run.mjs
//        (build first: cargo build --release -p wienx-server; npm run build in frontend/)
import { chromium } from "playwright-core";
import { spawn } from "node:child_process";
import { mkdtempSync, rmSync, existsSync, readFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import assert from "node:assert/strict";

const here = dirname(fileURLToPath(import.meta.url));
const root = join(here, "../..");
const port = 7897;
const base = `http://127.0.0.1:${port}`;
const home = mkdtempSync(join(tmpdir(), "wienx-e2e-"));
const executablePath = process.env.WIENX_E2E_BROWSER;
assert.ok(executablePath && existsSync(executablePath), "set WIENX_E2E_BROWSER to a Chromium executable");

const server = spawn(join(process.env.CARGO_TARGET_DIR ?? join(root, "target"), "release/wienx-server"), ["--bind", `127.0.0.1:${port}`, "--frontend", join(root, "frontend/dist")], {
  env: { ...process.env, WIENX_HOME: home },
  stdio: "ignore",
});
const api = async (method, path, body) => {
  const r = await fetch(`${base}/api/v1${path}`, { method, headers: body ? { "content-type": "application/json" } : {}, body: body ? JSON.stringify(body) : undefined });
  return { status: r.status, body: await r.json() };
};
let browser;
let failed = false;
const steps = [];
const step = async (name, run) => {
  await run();
  steps.push(name);
  console.log(`ok   ${name}`);
};

try {
  for (let i = 0; ; i++) {
    try {
      if ((await api("GET", "/system/health")).status === 200) break;
    } catch {
      assert.ok(i < 50, "the server did not start");
      await new Promise((r) => setTimeout(r, 100));
    }
  }
  // an answer from another server on this port (one left by a run that was cut off) is not this server
  await new Promise((r) => setTimeout(r, 300));
  assert.equal(server.exitCode, null, `the server ended at once: is port ${port} taken by another one?`);
  browser = await chromium.launch({ executablePath, args: ["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist"] });
  const page = await (await browser.newContext({ viewport: { width: 1440, height: 900 } })).newPage();
  const errors = [];
  page.on("pageerror", (e) => errors.push(e.message));
  const dialog = page.getByRole("dialog");

  await step("first run shows the introduction; skipping it is remembered", async () => {
    await page.goto(`${base}/#/dashboard`);
    await dialog.getByRole("button", { name: "Skip" }).click();
    await dialog.waitFor({ state: "detached" });
    assert.equal((await api("GET", "/settings")).body.onboarding_done, true);
    await page.getByRole("heading", { name: "No projects yet" }).waitFor();
  });

  await step("a project is created from the Projects page", async () => {
    await page.goto(`${base}/#/projects`);
    await page.getByRole("button", { name: /Create project|New project/ }).first().click();
    await dialog.getByLabel("Name").fill("Quartz");
    await dialog.getByLabel("Material or system").fill("SiO2");
    await dialog.getByRole("button", { name: "Create project" }).click();
    await page.getByRole("heading", { level: 1, name: "Quartz" }).waitFor();
    const projects = (await api("GET", "/projects")).body;
    assert.deepEqual(projects.map((p) => [p.name, p.material, p.has_structure]), [["Quartz", "SiO2", false]]);
  });

  await step("a CIF is imported through the review dialog and drawn", async () => {
    await page.goto(`${base}/#/structure`);
    await page.getByRole("button", { name: "Import", exact: true }).first().click();
    await dialog.locator("input[type=file]").setInputFiles(join(here, "quartz.cif"));
    await dialog.getByText(/6 symmetry operations listed in the file were applied/).waitFor();
    await dialog.getByRole("button", { name: "Accept structure" }).click();
    const strip = (await page.getByLabel("Structure summary").innerText()).replace(/\s+/g, " ");
    assert.match(strip, /Si3 O6/);
    assert.match(strip, /Sites 9/);
    assert.match(strip, /2\.6[45]\d* g\/cm³/);
    assert.equal(await page.locator(".tree__site").count(), 9);
    // Something other than the background is drawn in the 3D view.
    const canvas = page.locator(".viewport__frame canvas");
    await canvas.waitFor();
    await page.waitForTimeout(800);
    const shot = (await canvas.screenshot()).toString("base64");
    const colours = await page.evaluate(async (png) => {
      const image = new Image();
      image.src = `data:image/png;base64,${png}`;
      await image.decode();
      const copy = document.createElement("canvas");
      copy.width = image.width;
      copy.height = image.height;
      const ctx = copy.getContext("2d");
      ctx.drawImage(image, 0, 0);
      const data = ctx.getImageData(0, 0, copy.width, copy.height).data;
      const seen = new Set();
      for (let i = 0; i < data.length; i += 4 * 97) seen.add((data[i] << 16) | (data[i + 1] << 8) | data[i + 2]);
      return seen.size;
    }, shot);
    assert.ok(colours > 20, `the 3D view shows only ${colours} colours`);
  });

  await step("the symmetry search finds the six operations of the file", async () => {
    await page.getByRole("button", { name: "Analyse symmetry" }).click();
    await page.getByText("Detected automatically").waitFor();
    await page.getByText("Operations (6)").waitFor();
  });

  await step("the structure is saved to the project and survives a reload", async () => {
    await page.getByRole("button", { name: "Save", exact: true }).click();
    await page.waitForTimeout(800);
    const project = (await api("GET", "/projects")).body[0];
    assert.deepEqual([project.formula, project.site_count], ["Si3 O6", 9]);
    assert.ok(existsSync(join(project.path, "structure/structure.json")) && existsSync(join(project.path, "structure/structure.cif")));
    await page.reload();
    await page.getByLabel("Structure summary").waitFor();
    assert.equal(await page.locator(".tree__site").count(), 9);
  });

  await step("an edit can be undone and redone", async () => {
    const form = page.locator("details.fold", { hasText: "Add atom" }).first();
    await form.getByLabel("Element").selectOption("O");
    await form.getByLabel("u (fractional)").fill("0.9");
    await form.getByLabel("v (fractional)").fill("0.9");
    await form.getByLabel("w (fractional)").fill("0.9");
    await form.getByRole("button", { name: "Add atom" }).click();
    await page.waitForFunction(() => document.querySelectorAll(".tree__site").length === 10);
    await page.getByRole("button", { name: "Undo" }).click();
    await page.waitForFunction(() => document.querySelectorAll(".tree__site").length === 9);
    await page.getByRole("button", { name: "Redo" }).click();
    await page.waitForFunction(() => document.querySelectorAll(".tree__site").length === 10);
    await page.getByRole("button", { name: "Undo" }).click();
    await page.waitForFunction(() => document.querySelectorAll(".tree__site").length === 9);
  });

  await step("several atoms are selected by click, box and layer, deleted after a confirmation, and vacuum is added", async () => {
    const bar = page.getByRole("toolbar", { name: "Selection" });
    const count = () => bar.getByRole("status").innerText();
    await bar.getByText("Nothing selected (9 atoms)").waitFor();
    // Ctrl+click and Shift+click in the list
    const sites = page.locator(".tree__site");
    await sites.nth(0).click();
    await sites.nth(2).click({ modifiers: ["Control"] });
    await bar.getByText(/^2 atoms selected in \d+ layers? of \d+ along c$/).waitFor();
    await sites.nth(5).click({ modifiers: ["Shift"] });
    await bar.getByText(/^5 atoms selected/).waitFor();
    await bar.getByRole("button", { name: "Invert" }).click();
    await bar.getByText(/^4 atoms selected/).waitFor();
    await bar.getByRole("button", { name: "Clear" }).click();
    // a box over the whole view takes every atom that is drawn
    await bar.getByRole("button", { name: /^Box:/ }).click();
    const frame = await page.locator(".viewport__frame canvas").boundingBox();
    await page.mouse.move(frame.x + 4, frame.y + 4);
    await page.mouse.down();
    await page.mouse.move(frame.x + frame.width / 2, frame.y + frame.height / 2, { steps: 4 });
    await page.locator(".viewport__box").waitFor();
    await page.mouse.move(frame.x + frame.width - 4, frame.y + frame.height - 4, { steps: 4 });
    await page.mouse.up();
    await bar.getByText(/^9 atoms selected/).waitFor();
    assert.equal(await page.locator(".viewport__box").count(), 0);
    await bar.getByRole("button", { name: /^Atoms:/ }).click();
    await page.keyboard.press("Escape");
    await bar.getByText("Nothing selected (9 atoms)").waitFor();

    // layers along c as the engine finds them: quartz has its three Si at 0, 1/3, 2/3 with the O between
    const layersFold = page.locator("details.fold", { hasText: "Layers" }).first();
    await layersFold.locator("summary").click();
    const layers = page.getByRole("list", { name: "Layers along c" }).locator(".tree__layer");
    await layers.first().waitFor();
    const found = await layers.count();
    assert.ok(found >= 3 && found <= 9, `${found} layers along c`);
    const answer = (await api("POST", "/structures/layers", { structure: (await api("GET", `/projects/${(await api("GET", "/projects")).body[0].id}/structure`)).body.structure, axis: 2 })).body;
    assert.equal(answer.layers.length, found);
    assert.equal(answer.layers.flatMap((l) => l.sites).length, 9);
    assert.ok(Math.abs(answer.spacing - 5.405) < 0.01, `faces ${answer.spacing} Å apart`);
    await layers.nth(0).click();
    await layers.nth(1).click({ modifiers: ["Control"] });
    const chosen = answer.layers[0].sites.length + answer.layers[1].sites.length;
    await bar.getByText(new RegExp(`^${chosen} atoms? selected in 2 layers of ${found} along c$`)).waitFor();

    // hidden atoms are not drawn and not selected, and come back
    await bar.getByRole("button", { name: "Hide", exact: true }).click();
    await page.getByText(new RegExp(`^${chosen} of 9 atoms are hidden in this view`)).waitFor();
    await bar.getByRole("button", { name: "Show all" }).click();

    // deleting two layers asks first, is one step, and Undo brings them back
    await layers.nth(0).click();
    await layers.nth(1).click({ modifiers: ["Control"] });
    await bar.getByRole("button", { name: "Delete selected" }).click();
    await dialog.getByText(new RegExp(`${chosen} of 9 atoms will be removed.*2 of the ${found} layers along c, 2 of which are removed whole`)).waitFor();
    await dialog.getByRole("button", { name: `Delete ${chosen} atoms` }).click();
    await page.waitForFunction((n) => document.querySelectorAll(".tree__site").length === n, 9 - chosen);
    await page.getByRole("button", { name: "Undo" }).click();
    await page.waitForFunction(() => document.querySelectorAll(".tree__site").length === 9);

    // 10 Å of vacuum along c: the hexagonal cell gets 10 Å longer and nothing else changes
    const lattice = page.locator("details.fold", { hasText: "Apply cell parameters" }).first();
    const cell = async () => Promise.all(["a (Å)", "b (Å)", "c (Å)", "γ (°)"].map(async (name) => Number(await lattice.getByLabel(name, { exact: true }).inputValue())));
    const before = await cell();
    const vacuum = page.locator("details.fold", { hasText: "Add vacuum" }).first();
    await vacuum.locator("summary").click();
    await vacuum.getByLabel("Vacuum Z (along c) (Å)").fill("10");
    await vacuum.getByRole("button", { name: "Add vacuum" }).click();
    await page.getByText("● Unsaved changes").waitFor();
    await page.waitForTimeout(300);
    const after = await cell();
    assert.ok(Math.abs(after[2] - before[2] - 10) < 1e-5, `c went from ${before[2]} to ${after[2]}`);
    assert.deepEqual([after[0], after[1], after[3]], [before[0], before[1], before[3]]);
    assert.equal(await page.locator(".tree__site").count(), 9);
    await page.getByRole("button", { name: "Undo" }).click();
    await page.waitForFunction(() => document.querySelector(".studio__unsaved")?.textContent === "");
    assert.equal(await count(), "Nothing selected (9 atoms)");
  });

  await step("projects are renamed, duplicated, archived and moved to the trash", async () => {
    await page.goto(`${base}/#/projects`);
    await page.getByRole("button", { name: "Rename Quartz" }).click();
    await dialog.getByLabel("Name").fill("Alpha quartz");
    await dialog.getByRole("button", { name: "Save" }).click();
    await page.getByRole("button", { name: "Duplicate Alpha quartz" }).waitFor();
    await page.getByRole("button", { name: "Duplicate Alpha quartz" }).click();
    await dialog.getByLabel("Name of the copy").fill("Copy of quartz");
    await dialog.locator("button[type=submit]").click();
    await page.getByRole("button", { name: "Archive Copy of quartz" }).click();
    await page.waitForTimeout(500);
    let projects = (await api("GET", "/projects")).body;
    assert.deepEqual(projects.map((p) => [p.name, p.archived, p.site_count]).sort(), [["Alpha quartz", false, 9], ["Copy of quartz", true, 9]]);
    await page.getByRole("button", { name: "Delete Alpha quartz" }).click();
    await dialog.getByRole("button", { name: "Move to trash" }).click();
    await dialog.waitFor({ state: "detached" });
    await page.waitForTimeout(300);
    projects = (await api("GET", "/projects")).body;
    assert.deepEqual(projects.map((p) => p.name), ["Copy of quartz"]);
  });

  await step("the numerical verification runs and every test passes", async () => {
    await page.goto(`${base}/#/validation`);
    await page.getByRole("button", { name: "Run numerical verification" }).click();
    await page.getByText("12 passed, 0 failed, 12 in total").waitFor();
  });

  await step("pages without an engine say so and show no figures", async () => {
    await page.goto(`${base}/#/results`);
    await page.getByText(/not available|not implemented/i).first().waitFor();
  });

  await step("a silicon calculation is started from its struct file, runs in the real engine and converges", async () => {
    const project = (await api("POST", "/projects", { name: "Silicon run" })).body;
    await page.goto(`${base}/#/jobs`);
    await page.reload(); // the project was made behind the back of the page
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Silicon run" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/reference/si/si.struct"));
    await dialog.getByText(/si\.struct \(/).waitFor();
    // the k-mesh by its divisions: the engine counts the k-points and refuses what the lattice does not allow
    for (const [label, value] of [["Kx", "8"], ["Ky", "8"], ["Kz", "8"]]) await dialog.getByLabel(label, { exact: true }).fill(value);
    await dialog.getByRole("button", { name: "Count k-points" }).click();
    await dialog.getByText(/^8 × 8 × 8 = 512 k-points in the whole Brillouin zone, 29 in the irreducible wedge \(contains Γ: the symmetry allows no shift; lattice F, 2 atoms in the cell\)\.$/).waitFor();
    await dialog.getByLabel("Kz", { exact: true }).fill("4");
    await dialog.getByRole("button", { name: "Count k-points" }).click();
    await dialog.getByText(/the lattice needs equal divisions along reciprocal vectors 1 and 3, got 8 and 4/).waitFor();
    for (const label of ["Kx", "Ky", "Kz"]) await dialog.getByLabel(label, { exact: true }).fill("");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("10");
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.001");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "si" }).waitFor();
    // 7 iterations and this energy: the same as `wienx calculate` and as WIEN2k's own choices give for this mesh
    await page.getByText("Converged after 7 iterations").waitFor({ timeout: 180000 });
    await page.getByText("-1159.95529945 Ry").waitFor();
    await page.getByText("0.603 eV").waitFor();
    assert.equal(await page.getByRole("table", { name: "SCF iterations" }).getByRole("row").count(), 8);
    const jobs = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.deepEqual(jobs.map((j) => [j.job.name, j.job.state, j.result, j.iterations, j.energy]), [["si", "completed", "converged", 7, "-1159.95529945"]]);
    assert.deepEqual(jobs[0].job.init_options, ["-prec", "1", "-numk", "10", "-vxc", "PBE"]);
    // the same question through the API, and the settings as options of the engine
    const mesh = await api("POST", "/jobs/kmesh", { project_id: project.id, name: "k", struct_file: readFileSync(join(here, "../../validation/reference/si/si.struct"), "utf8"), settings: { kmesh: [4, 4, 4] } });
    assert.deepEqual([mesh.status, mesh.body.points, mesh.body.irreducible, mesh.body.lattice], [200, 64, 8, "F"]);
    assert.equal((await api("POST", "/jobs/kmesh", { project_id: project.id, name: "k", settings: {} })).status, 400);
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.scf", exact: true }).click();
    await page.getByLabel("Content of case.scf").getByText(/:ENE/).first().waitFor();
    await page.goto(`${base}/#/projects/${project.id}`);
    await page.getByRole("row", { name: /si/ }).getByText("Converged after 7 iterations").waitFor();
  });

  await step("sphere radii by hand: the real engine lists the atoms, nn refuses overlapping spheres, and the calculation runs with the radius that was accepted", async () => {
    const project = (await api("POST", "/projects", { name: "Silicon radii" })).body;
    const structFile = readFileSync(join(here, "../../validation/reference/si/si.struct"), "utf8");
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Silicon radii" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/reference/si/si.struct"));
    await dialog.getByText(/si\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("si radii");
    // the section stands before the choice of the symmetry
    const before = await dialog.getByText("RMT / X nn Parameters").evaluate((node) => {
      const symmetry = [...document.querySelectorAll("label")].find((label) => label.textContent.trim() === "Symmetry");
      return symmetry !== undefined && (node.compareDocumentPosition(symmetry) & Node.DOCUMENT_POSITION_FOLLOWING) !== 0;
    });
    assert.equal(before, true);
    await dialog.getByText("RMT / X nn Parameters").click();
    await dialog.getByLabel("Enable manual RMT configuration").check();
    const radii = dialog.getByRole("table", { name: "Sphere radii" });
    await radii.waitFor();
    // one inequivalent atom, with the radius of the file and the one setrmt would choose
    assert.equal(await radii.getByRole("row").count(), 2);
    const radius = dialog.getByLabel(/^RMT of atom 1 /);
    const listed = (await api("POST", "/jobs/spheres", { project_id: project.id, name: "s", struct_file: structFile })).body;
    assert.deepEqual([listed.atoms.length, listed.atoms[0].element, listed.atoms[0].atomic_number, listed.atoms[0].multiplicity, listed.radii_from], [1, "Si", 14, 2, "file"]);
    assert.equal(Number(await radius.inputValue()), listed.atoms[0].rmt);
    await radii.getByText(listed.atoms[0].estimate.toFixed(2)).first().waitFor();
    // the atoms are 4.4438 bohr apart: spheres of 2.3 overlap, and nothing is changed or accepted
    await radius.fill("2.3");
    await dialog.getByRole("button", { name: "Run X nn" }).click();
    await dialog.getByText(/The spheres of atom 1 \(Si\) and atom 1 \(Si\) overlap by 0\.156\d bohr: their distance is 4\.443\d bohr, their radii together 4\.6000\./).waitFor();
    assert.equal(await radius.inputValue(), "2.3");
    assert.equal(await dialog.getByRole("button", { name: "Accept RMT settings and continue" }).isDisabled(), true);
    await radii.getByText("Invalid").waitFor();
    // a radius of 2.0 with neighbours up to three times the nearest distance
    await radius.fill("2.0");
    await dialog.getByLabel("Enable X nn").check();
    await dialog.getByLabel("Nearest-neighbour distance factor (f)").fill("3");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("10");
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.001");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await dialog.getByText("Run X nn for these radii first: the spheres are checked before the calculation starts.").waitFor();
    await dialog.getByRole("button", { name: "Run X nn" }).click();
    await dialog.getByText("No spheres overlap (x nn (factor 3)).").waitFor();
    const neighbours = dialog.getByRole("table", { name: "Nearest neighbours" });
    await neighbours.getByText(/^4 × Si at 4\.444, 12 × Si at 7\.257, 12 × Si at 8\.509, 6 × Si at 10\.26\d/).waitFor();
    await radii.getByText("Valid", { exact: true }).waitFor();
    await dialog.getByRole("button", { name: "View X nn output" }).click();
    await dialog.getByLabel("Output of X nn").getByText(/SUMS TO 4\.00000  LT\.  NN-DIST= 4\.44379/).waitFor();
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await dialog.getByText("Accept the radii that X nn found valid to go on.").waitFor();
    await dialog.getByRole("button", { name: "Accept RMT settings and continue" }).click();
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "si radii" }).waitFor();
    await page.getByText(/Converged after \d+ iterations/).waitFor({ timeout: 180000 });
    await page.getByText("atom 1 (Si) 2.0 bohr").waitFor();
    await page.getByText("spheres checked before the symmetry was set up, neighbours up to 3 × the nearest distance").waitFor();
    // what nn found for the spheres this calculation ran with is on its page
    const ran = page.getByRole("table", { name: "Nearest neighbours" });
    await ran.getByText("by hand").waitFor();
    await ran.getByText(/^4 × Si at 4\.444, 12 × Si at 7\.257/).waitFor();
    const checked = (await api("GET", `/jobs/${(await api("GET", `/projects/${project.id}/jobs`)).body[0].job.id}`)).body.spheres;
    assert.deepEqual([checked.factor, checked.valid, checked.atoms[0].rmt, checked.atoms[0].by_hand, checked.atoms[0].coordination], [3, true, 2, true, 4]);
    const [job] = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.deepEqual(job.job.init_options, ["-prec", "1", "-numk", "10", "-vxc", "PBE", "-rmt", "1:Si:2.0", "-nn", "3"]);
    assert.deepEqual([job.job.state, job.result], ["completed", "converged"]);
    // the struct file the cycle ran with has the radius given, and nn was run with the factor asked for
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.struct", exact: true }).click();
    await page.getByLabel("Content of case.struct").getByText(/RMT=\s*2\.0000/).first().waitFor();
    // another calculation with these settings: the dialog opens with them and with the struct file as it was given
    assert.deepEqual(job.job.settings, { precision: 1, functional: "PBE", kpoints: 10, energy_limit: "0.001", max_iterations: 40, radii: [{ atom: 1, element: "Si", radius: "2.0" }], nn_factor: "3" });
    await page.getByRole("button", { name: "New calculation with these settings" }).click();
    await dialog.getByText(/The fields are filled with the settings of “si radii” and the struct file it was given\./).waitFor();
    assert.equal(await dialog.getByLabel("Name").inputValue(), "si radii (again)");
    assert.equal(await dialog.getByLabel("Enable manual RMT configuration").isChecked(), true);
    assert.equal(await dialog.getByLabel("Nearest-neighbour distance factor (f)").inputValue(), "3");
    await dialog.getByRole("button", { name: "Read the atoms of the structure" }).click();
    await dialog.getByRole("table", { name: "Sphere radii" }).waitFor();
    assert.equal(await dialog.getByLabel(/^RMT of atom 1 /).inputValue(), "2.0");
    // the file is the one given then, with its radius of 2.1, not the one the calculation wrote its 2.0 into
    await dialog.getByRole("table", { name: "Sphere radii" }).getByText("(file: 2.10)").waitFor();
    await dialog.getByRole("button", { name: "Run X nn" }).click();
    await dialog.getByText("No spheres overlap (x nn (factor 3)).").waitFor();
    await dialog.getByRole("button", { name: "Accept RMT settings and continue" }).click();
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "si radii (again)" }).waitFor();
    await page.getByText(/Converged after \d+ iterations/).waitFor({ timeout: 180000 });
    const both = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.equal(both.length, 2);
    const again = both.find((entry) => entry.job.name === "si radii (again)");
    assert.deepEqual(again.job.settings, job.job.settings);
    assert.deepEqual(again.job.init_options, job.job.init_options);
    // the same settings on the same file: the same energy
    const first = both.find((entry) => entry.job.name === "si radii");
    assert.deepEqual([again.result, again.iterations, again.energy], [first.result, first.iterations, first.energy]);
    // the same through the API: radii for other atoms, and radii with a reduction, are refused
    const wrong = await api("POST", "/jobs/spheres", { project_id: project.id, name: "s", struct_file: structFile, settings: { radii: [{ atom: 1, element: "Ge", radius: "2.0" }] } });
    assert.equal(wrong.status, 400);
    assert.match(wrong.body.error.message, /in the struct file it is Si/);
    const together = await api("POST", "/jobs", { project_id: project.id, name: "no", struct_file: structFile, settings: { radii: [{ atom: 1, element: "Si", radius: "2.0" }], radius_reduction: "3" } });
    assert.equal(together.status, 400);
    assert.match(together.body.error.message, /do not go together/);
  });

  await step("a calculation from the structure of a project: the engine finds symmetry and sphere radii", async () => {
    // silicon as 8 atoms in its cubic cell, stored in a project as the structure editor would store it
    const project = (await api("POST", "/projects", { name: "Silicon cell" })).body;
    const content = readFileSync(join(here, "../../validation/reference/si/si.struct"), "utf8");
    const imported = (await api("POST", "/structures/import", { format: "wien2k-struct", filename: "si.struct", content })).body;
    assert.equal(imported.structure.sites.length, 8);
    assert.equal((await api("PUT", `/projects/${project.id}/structure`, imported.structure)).status, 200);
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Silicon cell" });
    await dialog.getByLabel("Structure", { exact: true }).selectOption("project");
    assert.equal(await dialog.getByLabel("Symmetry").inputValue(), "find");
    await dialog.getByLabel("Name").fill("cell");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("10");
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.001");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "cell" }).waitFor();
    // the same as `wienx struct expand -elements` and `wienx calculate -sgroup -setrmt` give on the command line
    await page.getByText("Converged after 7 iterations").waitFor({ timeout: 180000 });
    await page.getByText("-1159.95500608 Ry").waitFor();
    await page.getByText("0.599 eV").waitFor();
    const [job] = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.deepEqual([job.job.from_structure, job.job.find_symmetry, job.job.set_radii], [true, true, true]);
    // what its process used was measured, and the figures fit together
    const usage = job.job.usage;
    const cores = (await api("GET", "/system/resources")).body.cpu.logical_cores;
    assert.ok(usage.cpu_seconds > 0 && usage.cpu_seconds <= job.elapsed_seconds * cores + 0.5, JSON.stringify([usage, job.elapsed_seconds]));
    assert.ok(usage.peak_memory_bytes > 10 * 1024 * 1024 && usage.memory_bytes === null, JSON.stringify(usage));
    await page.getByText(/cores busy on average/).waitFor();
    // the engine's estimate of the memory, made before the cycle, against what was measured
    const ratio = job.estimated_memory_bytes / usage.peak_memory_bytes;
    assert.ok(ratio > 0.75 && ratio < 1.35, `estimated ${job.estimated_memory_bytes}, measured ${usage.peak_memory_bytes}`);
    await page.getByText(/estimated by the engine before the cycle/).waitFor();
    await page.getByText(/^largest \d/).waitFor();
    // 8 atoms were given; the engine computed the face-centred cell with one of them
    const given = (await api("GET", `/jobs/${job.job.id}/files/case.struct_given`)).body.text;
    const used = (await api("GET", `/jobs/${job.job.id}/files/case.struct`)).body.text;
    assert.match(given.split("\n")[1], /^P   LATTICE,NONEQUIV\.ATOMS: {2}8/);
    assert.match(used.split("\n")[1], /^F   LATTICE,NONEQUIV\.ATOMS: {2}1 227 Fd-3m/);
  });

  await step("a calculation cancelled while it runs is continued from its page and converges to the same energy", async () => {
    const project = (await api("GET", "/projects")).body.find((entry) => entry.name === "Silicon cell");
    const settings = { precision: 1, functional: "PBE", kpoints: 10, energy_limit: "0.001", max_iterations: 40 };
    const made = (await api("POST", "/jobs", { project_id: project.id, name: "stopped and continued", settings })).body;
    const id = made.job.id;
    // let it finish an iteration, then end the process
    for (;;) {
      const now = (await api("GET", `/jobs/${id}`)).body;
      assert.notEqual(now.job.state, "completed", "the calculation ended before it could be cancelled");
      if (now.iterations >= 1) break;
      await new Promise((resolve) => setTimeout(resolve, 50));
    }
    const cancelled = (await api("POST", `/jobs/${id}/cancel`)).body;
    assert.deepEqual([cancelled.job.state, cancelled.can_continue], ["cancelled", true]);
    const before = cancelled.iterations;
    await page.goto(`${base}/#/jobs/${id}`);
    await page.getByRole("heading", { level: 1, name: "stopped and continued" }).waitFor();
    await page.getByRole("button", { name: "Continue" }).click();
    await page.getByText(/Converged after \d+ iterations/).waitFor({ timeout: 180000 });
    const done = (await api("GET", `/jobs/${id}`)).body;
    assert.deepEqual([done.job.state, done.job.continued, done.result, done.can_continue], ["completed", 1, "converged", false]);
    // the iterations of both runs are one record, numbered on; the initialisation was not repeated
    assert.ok(done.iterations > before);
    assert.deepEqual(done.iteration_records.map((entry) => entry.number), done.iteration_records.map((_, index) => index + 1));
    const events = (await api("GET", `/jobs/${id}/log`)).body.text;
    assert.equal(events.split("init: done").length - 1, 1, "the initialisation ran once");
    // the uninterrupted calculation of the step before gave -1159.95500608 Ry with the limit 0.001 Ry
    assert.ok(Math.abs(Number(done.energy) - -1159.95500608) < 0.001, `energy ${done.energy}`);
  });

  await step("two calculations run at the same time; one is stopped after its iteration and continued without loss", async () => {
    const project = (await api("GET", "/projects")).body.find((entry) => entry.name === "Silicon cell");
    const before = (await api("GET", "/settings")).body;
    assert.equal((await api("PUT", "/settings", { ...before, concurrent_jobs: 2, thread_budget: 2 })).status, 200);
    const settings = { precision: 1, functional: "PBE", kpoints: 10, energy_limit: "0.001", max_iterations: 40 };
    const submit = async (name) => (await api("POST", "/jobs", { project_id: project.id, name, settings })).body.job;
    const [one, other] = [await submit("stopped in time"), await submit("beside it")];
    assert.deepEqual([one.threads, other.threads], [1, 1], "the budget of 2 threads is shared out");
    // both run at once: neither waits for the other
    for (;;) {
      const states = [(await api("GET", `/jobs/${one.id}`)).body.job.state, (await api("GET", `/jobs/${other.id}`)).body.job.state];
      assert.ok(!states.includes("completed"), "a calculation ended before both were seen running");
      if (states.every((state) => state === "running")) break;
      await new Promise((resolve) => setTimeout(resolve, 20));
    }
    await page.goto(`${base}/#/jobs/${one.id}`);
    await page.getByRole("heading", { level: 1, name: "stopped in time" }).waitFor();
    await page.getByRole("button", { name: "Stop after this iteration" }).click();
    await page.getByText(/Stopped after \d+ iterations?/).waitFor({ timeout: 120000 });
    const stopped = (await api("GET", `/jobs/${one.id}`)).body;
    assert.deepEqual([stopped.job.state, stopped.result, stopped.can_continue], ["completed", "stopped", true]);
    assert.ok(stopped.iterations >= 1 && stopped.iterations < 7, `stopped after ${stopped.iterations} iterations`);
    await page.getByRole("button", { name: "Continue" }).click();
    await page.getByText("Converged after 7 iterations").waitFor({ timeout: 180000 });
    // with the history of the mixer kept: the iterations and the energy of the calculation that was never stopped
    await page.getByText("-1159.95500608 Ry").waitFor();
    const done = (await api("GET", `/jobs/${one.id}`)).body;
    assert.deepEqual([done.job.continued, done.iterations, done.energy], [1, 7, "-1159.95500608"]);
    for (;;) {
      const beside = (await api("GET", `/jobs/${other.id}`)).body;
      if (beside.job.state === "completed") {
        assert.deepEqual([beside.result, beside.iterations, beside.energy], ["converged", 7, "-1159.95500608"]);
        break;
      }
      assert.equal(beside.job.state, "running");
      await new Promise((resolve) => setTimeout(resolve, 200));
    }
    assert.equal((await api("PUT", "/settings", before)).status, 200);
  });

  await step("the memory limit: a calculation waits until it fits beside another, and one that exceeds it alone is ended", async () => {
    const project = (await api("GET", "/projects")).body.find((entry) => entry.name === "Silicon cell");
    const before = (await api("GET", "/settings")).body;
    const settings = { precision: 1, functional: "PBE", kpoints: 10, energy_limit: "0.001", max_iterations: 40 };
    const submit = async (name) => (await api("POST", "/jobs", { project_id: project.id, name, settings })).body.job;
    const ended = async (id) => {
      for (;;) {
        const now = (await api("GET", `/jobs/${id}`)).body;
        if (!["queued", "running"].includes(now.job.state)) return now;
        await new Promise((resolve) => setTimeout(resolve, 100));
      }
    };
    // what such a calculation holds at most was measured in the steps before
    const known = (await api("GET", `/projects/${project.id}/jobs`)).body.map((entry) => entry.job.usage.peak_memory_bytes);
    const peak = Math.max(...known);
    assert.ok(peak > 32 * 1024 * 1024, `the largest memory measured so far is ${peak} bytes`);
    // room for one and a half: two may run at the same time, but the second must wait for the first
    assert.equal((await api("PUT", "/settings", { ...before, concurrent_jobs: 2, memory_limit_bytes: Math.round(peak * 1.5) })).status, 200);
    const first = await submit("fits");
    const second = await submit("waits for memory");
    await page.goto(`${base}/#/jobs/${second.id}`);
    await page.getByText(/Waiting for memory: \d+ MiB \(taken from the largest running calculation\)/).waitFor({ timeout: 120000 });
    assert.equal((await api("GET", `/jobs/${first.id}`)).body.job.state, "running");
    const [one, other] = [await ended(first.id), await ended(second.id)];
    for (const job of [one, other]) {
      assert.deepEqual([job.result, job.iterations, job.energy, job.job.displaced], ["converged", 7, "-1159.95500608", 0]);
    }
    assert.ok(other.job.started_at >= one.job.finished_at, "the second started when the first had ended");
    // far less than one needs: alone it cannot wait for anything, it is ended and says why
    assert.equal((await api("PUT", "/settings", { ...before, memory_limit_bytes: 32 * 1024 * 1024 })).status, 200);
    const large = await submit("too large");
    const failed = await ended(large.id);
    assert.equal(failed.job.state, "failed");
    assert.match(failed.job.message, /^ended by the memory check: the calculations used \d+ MiB, the memory limit is 32 MiB; the calculation does not fit into the limit$/);
    assert.equal((await api("PUT", "/settings", before)).status, 200);
  });

  await step("the system monitor shows this machine", async () => {
    await page.goto(`${base}/#/system`);
    const cpu = (await api("GET", "/system/resources")).body.cpu;
    await page.getByText(cpu.model).first().waitFor();
  });

  await step("a spin-polarized calculation of bcc iron runs in the real engine and shows its moment", async () => {
    const project = (await api("POST", "/projects", { name: "Iron run" })).body;
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Iron run" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/golden/msr1_fe_sp/in.struct"));
    await dialog.getByText(/in\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("iron");
    await dialog.getByLabel("Magnetism").selectOption({ label: "Spin-polarized (collinear)" });
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("100");
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.001");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "iron" }).waitFor();
    // iterations, energy and moment as init_lapw -b -sp -prec 1 -numk 100 and runsp_lapw -ec 0.001 of WIEN2k 24.1
    // give them (compared by hand on 2026-12-25; a loose limit, so the numbers are those of this short run)
    await page.getByText("Converged after 10 iterations").waitFor({ timeout: 180000 });
    await page.getByText("-2545.59815276 Ry").waitFor();
    await page.getByText("2.21235 μB").waitFor();
    await page.getByRole("columnheader", { name: "Spin moment (μB)" }).waitFor();
    const [job] = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.deepEqual(job.job.init_options, ["-prec", "1", "-numk", "100", "-vxc", "PBE", "-sp"]);
    assert.deepEqual(job.job.scf_options, ["-ec", "0.001", "-i", "40", "-sp"]);
    const detail = (await api("GET", `/jobs/${job.job.id}`)).body;
    assert.equal(detail.end.moment, "2.21235");
    assert.equal(detail.iteration_records.length, 10);
    assert.ok(detail.iteration_records.every((record) => /^\d\.\d{5}$/.test(record.moment)), JSON.stringify(detail.iteration_records));
  });

  await step("an antiferromagnet: chromium with the operation between its spins runs for spin up only", async () => {
    const project = (await api("POST", "/projects", { name: "Chromium run" })).body;
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Chromium run" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/reference/magnetism/cr_afm.struct"));
    await dialog.getByText(/cr_afm\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("chromium");
    await dialog.getByLabel("Magnetism").selectOption({ label: "Spin-polarized (collinear)" });
    await dialog.getByLabel("Starting moments").fill("ud");
    // a translation that is none of the crystal would end the job; a text that is no operation is not sent
    await dialog.getByLabel("Operation between the spins").fill("half a cell");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("100");
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.001");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await dialog.getByText(/The operation is the word auto, a translation such as/).waitFor();
    // the program is left to find the operation: the translation by half the diagonal of the cell
    await dialog.getByLabel("Operation between the spins").fill("auto");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "chromium" }).waitFor();
    await page.getByText("Antiferromagnet", { exact: true }).waitFor();
    // iterations and energy as init_lapw -b -sp -prec 1 -numk 100 with the moments ud, afminput with this
    // translation and runafm_lapw -ec 0.001 of WIEN2k 24.1 give them (compared on 2026-12-26)
    await page.getByText("Converged after 10 iterations").waitFor({ timeout: 180000 });
    await page.getByText("-4203.55857030 Ry").waitFor();
    const [job] = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.equal(job.job.spin_operation, "auto");
    assert.deepEqual(job.job.init_options, ["-prec", "1", "-numk", "100", "-vxc", "PBE", "-sp", "-moments", "ud"]);
    assert.deepEqual(job.job.scf_options, ["-ec", "0.001", "-i", "40", "-sp", "-afm"]);
    const detail = (await api("GET", `/jobs/${job.job.id}`)).body;
    assert.equal(detail.end.moment, "0.00000");
    assert.equal(detail.iteration_records.length, 10);
    // the rules are those of afminput of WIEN2k, and the moments of the two atoms are opposite
    const rules = (await api("GET", `/jobs/${job.job.id}/files/case.inclmcopy`)).body.text;
    assert.equal(rules, readFileSync(join(here, "../../validation/reference/magnetism/cr_afm.inclmcopy"), "utf8"));
    const scf = (await api("GET", `/jobs/${job.job.id}/files/case.scf`)).body.text;
    const moment = (atom) => scf.split("\n").filter((line) => line.startsWith(`:MMI00${atom}`)).pop().trim().split(/\s+/).pop();
    assert.equal(moment(1), "0.91002");
    assert.equal(moment(2), "-0.91002");
  });

  await step("a silicon calculation with a band structure and densities of states: what the real engine wrote is drawn", async () => {
    const project = (await api("POST", "/projects", { name: "Silicon bands" })).body;
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Silicon bands" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/reference/si/si.struct"));
    await dialog.getByText(/si\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("si bands");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("10");
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.001");
    await dialog.getByLabel("Band structure").selectOption({ label: "After the cycle has converged" });
    await dialog.getByLabel("Atom that weights the bands").fill("1");
    await dialog.getByLabel("Part of its charge").selectOption({ label: "p" });
    await dialog.getByLabel("Densities of states").selectOption({ label: "After the cycle has converged" });
    await dialog.getByLabel("k-points for the densities of states").fill("200");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "si bands" }).waitFor();
    // the cycle is the one of the calculation without bands above: same iterations, same energy
    await page.getByText("Converged after 7 iterations").waitFor({ timeout: 180000 });
    await page.getByText("-1159.95529945 Ry").waitFor();
    await page.getByRole("tab", { name: "Band structure" }).click();
    const plot = page.getByRole("img", { name: /^Band structure: \d+ bands along the path, energies in eV$/ });
    await plot.waitFor();
    const [job] = (await api("GET", `/projects/${project.id}/jobs`)).body;
    assert.deepEqual(job.job.bands_options, ["-atom", "1", "-part", "p"]);
    const bands = (await api("GET", `/jobs/${job.job.id}/bands`)).body;
    const [spin] = bands.spins;
    // the usual path of the fcc lattice, about 100 k-points, no jump
    assert.deepEqual(spin.ticks.map((t) => t.label), ["W", "L", "GAMMA", "X", "W", "K"]);
    assert.equal(spin.distance.length, 101);
    assert.deepEqual(spin.jumps, []);
    assert.equal(await plot.locator("path.chart__line").count(), spin.bands.length);
    // the states have their names (GAMMA of silicon: the group Oh, the top of the valence band threefold G5+),
    // and the lines follow them
    assert.equal(spin.links.length, 100);
    assert.equal(spin.symmetry.length, 101);
    const atGamma = spin.symmetry[spin.distance.indexOf(spin.ticks[2].distance)];
    assert.equal(atGamma.group, "Oh");
    assert.deepEqual(atGamma.labels.slice(0, 4), ["G1+", "G5+", "G5+", "G5+"]);
    await page.getByText(/joined by straight lines that follow the irreducible representations of the states/).waitFor();
    await page.getByText("Irreducible representations at the corners of the path").click();
    await page.getByRole("row", { name: /^Γ Oh .* G5\+ \(3\)/ }).waitFor();
    // silicon: four valence bands, their top at GAMMA and near the Fermi energy of the cycle, and a gap above
    const gamma = spin.distance.indexOf(spin.ticks[2].distance);
    const top = Math.max(...spin.bands[3]);
    assert.equal(spin.bands[3][gamma], top);
    assert.ok(Math.abs(top) < 0.2, `valence band maximum at ${top} eV`);
    const gap = Math.min(...spin.bands[4]) - top;
    assert.ok(gap > 0.3 && gap < 0.9, `gap on the path ${gap} eV`);
    // the bands are weighted by the p charge of the atom: the lowest band is s-like at GAMMA, the top of the
    // valence band p-like, and the plot shows dots for it
    assert.deepEqual(bands.weight, { atoms: [1], part: "p" });
    assert.ok(spin.weights[0][gamma] < 1e-3, `p share of the lowest state at GAMMA ${spin.weights[0][gamma]}`);
    assert.ok(spin.weights[3][gamma] > 0.2, `p share of the valence band maximum ${spin.weights[3][gamma]}`);
    assert.ok((await plot.locator("path.bands__weight").count()) > 0);
    await page.getByText(/The dots grow with the p charge of atom 1/).waitFor();
    // the k-mesh files of the cycle are as before: the list of files still holds them
    const files = (await api("GET", `/jobs/${job.job.id}/files`)).body.map((f) => f.name);
    for (const name of ["case.energy", "case.vector", "case.bands.agr", "case.spaghetti_ene", "case.klist_band", "case.bands.json", "case.qtl_band"]) assert.ok(files.includes(name), name);
    // the densities of states: the total first, the parts of the atom to choose from
    await page.getByRole("tab", { name: "Densities of states" }).click();
    await page.getByRole("img", { name: /^Density of states, Total: \d+ energies from / }).waitFor();
    assert.deepEqual(job.job.dos_options, ["-numk", "200"]);
    const dos = (await api("GET", `/jobs/${job.job.id}/dos`)).body;
    // on a mesh of its own, denser than the 10 k-points of the cycle
    assert.equal(dos.own_mesh, true);
    assert.ok(dos.k_points > 1, `${dos.k_points} inequivalent k-points`);
    const [only] = dos.spins;
    assert.deepEqual(only.columns.map((c) => `${c.atom} ${c.part}`), ["0 total", "1 total", "1 s", "1 p", "1 d"]);
    assert.equal(only.columns[1].atoms_counted, 2);
    // silicon: eight valence electrons below the gap (the sum over the sampled, smoothed curve comes near it), and the s and p parts of the two spheres within the total
    const width = only.energies[1] - only.energies[0];
    const below = (column) => only.energies.reduce((sum, e, i) => (e < 0.25 ? sum + column.density[i] * width : sum), 0);
    assert.ok(Math.abs(below(only.columns[0]) - 8) < 0.25, `${below(only.columns[0])} states below the gap`);
    const inSpheres = below(only.columns[1]);
    assert.ok(inSpheres > 3 && inSpheres < 8, `${inSpheres} of them in the spheres`);
    assert.ok(Math.abs(2 * (below(only.columns[2]) + below(only.columns[3]) + below(only.columns[4])) - inSpheres) < 0.15);
    await page.getByLabel("Density shown").selectOption({ label: "Si (atom 1): p" });
    await page.getByRole("img", { name: /^Density of states, Si \(atom 1\): p: / }).waitFor();
    for (const name of ["case.qtl_dos", "case.kgen_dos", "case.klist", "case.vector", "case.int", "case.dos1", "case.dos1ev", "case.dos.json"]) assert.ok(files.includes(name), name);
    // a calculation without a band structure answers that it has none
    const without = (await api("GET", "/jobs")).body.find((j) => (j.job.bands_options ?? null) === null);
    assert.equal((await api("GET", `/jobs/${without.job.id}/bands`)).status, 404);
    assert.equal((await api("GET", `/jobs/${without.job.id}/dos`)).status, 404);
  });

  await step("the iron calculation that has converged is asked for bands and densities of states afterwards; its cycle stays as it was", async () => {
    const iron = (await api("GET", "/jobs")).body.find((j) => j.job.name === "iron");
    assert.equal(iron.can_post_process, true);
    assert.equal(iron.job.bands_options ?? null, null);
    const before = (await api("GET", `/jobs/${iron.job.id}`)).body;
    await page.goto(`${base}/#/jobs/${iron.job.id}`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "iron" }).waitFor();
    assert.equal(await page.getByRole("tab", { name: "Band structure" }).count(), 0);
    await page.getByRole("button", { name: "Bands, densities of states, optical spectra" }).click();
    await dialog.getByLabel("Band structure").selectOption({ label: "Yes" });
    await dialog.getByLabel("Atom that weights the bands").fill("1");
    await dialog.getByLabel("Part of its charge").selectOption({ label: "d" });
    await dialog.getByLabel("Densities of states").selectOption({ label: "Yes" });
    await dialog.getByLabel("k-points for the densities of states").fill("300");
    await dialog.getByRole("button", { name: "Start" }).click();
    const finished = async (runs) => {
      for (let n = 0; n < 1200; n += 1) {
        const now = (await api("GET", `/jobs/${iron.job.id}`)).body;
        if (now.job.post_runs === runs && now.job.state === "completed") return now;
        await new Promise((resolve) => setTimeout(resolve, 250));
      }
      throw new Error("the job does not come back");
    };
    const after = await finished(1);
    assert.equal(after.job.message, "");
    assert.deepEqual(after.job.bands_options, ["-atom", "1", "-part", "d"]);
    assert.deepEqual(after.job.dos_options, ["-numk", "300"]);
    assert.deepEqual([after.can_post_process, after.post_processing, after.can_continue], [true, false, false]);
    // the cycle was not run again: the same iterations and the same end
    assert.deepEqual(after.iteration_records, before.iteration_records);
    assert.deepEqual(after.end, before.end);
    await page.getByText("Converged after 10 iterations").waitFor();
    await page.getByText("-2545.59815276 Ry").waitFor();
    // both spins of the bcc lattice on its usual path, weighted by the d charge of the atom
    await page.getByRole("tab", { name: "Band structure" }).click();
    await page.getByRole("img", { name: /^Band structure/ }).first().waitFor();
    const bands = (await api("GET", `/jobs/${iron.job.id}/bands`)).body;
    assert.deepEqual(bands.spins.map((s) => s.spin), ["up", "dn"]);
    assert.deepEqual(bands.weight, { atoms: [1], part: "d" });
    assert.equal(bands.spins[0].ticks[0].label, "GAMMA");
    await page.getByRole("tab", { name: "Densities of states" }).click();
    await page.getByRole("img", { name: /^Density of states, Total: / }).waitFor();
    const dos = (await api("GET", `/jobs/${iron.job.id}/dos`)).body;
    assert.equal(dos.own_mesh, true);
    assert.deepEqual(dos.spins.map((s) => s.spin), ["up", "dn"]);
    // iron: with the eigenvalues of case.in1 the curve of the majority spin would end below the Fermi energy
    // (only nine bands at every k-point); the engine asked lapw1 for more, both curves reach the 8 eV asked for,
    // and the states below the Fermi energy differ by the moment of the cycle
    assert.ok(dos.eigenvalues_above_fermi_ry > 1.5, `eigenvalues up to ${dos.eigenvalues_above_fermi_ry} Ry`);
    for (const spin of dos.spins) assert.ok(spin.energies.at(-1) > 7.9, `spin ${spin.spin} ends at ${spin.energies.at(-1)} eV`);
    const filled = (spin) => {
      const width = spin.energies[1] - spin.energies[0];
      return spin.energies.reduce((sum, e, i) => (e < 0 ? sum + spin.columns[0].density[i] * width : sum), 0);
    };
    const moment = filled(dos.spins[0]) - filled(dos.spins[1]);
    assert.ok(Math.abs(moment - 2.21235) < 0.1, `moment from the densities of states ${moment}`);
    assert.equal(await page.getByRole("note").count(), 0);
    // the files of the k-mesh of the cycle are back, and none is left under the name it waited with
    const files = (await api("GET", `/jobs/${iron.job.id}/files`)).body.map((f) => f.name);
    for (const name of ["case.vectorup", "case.vectordn", "case.energyup", "case.klist", "case.qtlup_band", "case.qtldn_dos", "case.bands.json", "case.dos.json"]) assert.ok(files.includes(name), name);
    assert.deepEqual(files.filter((name) => name.endsWith(".of_the_mesh")), []);

    // a path that cannot be made: the job is completed as before, says what is missing, and keeps its plot
    const asked = await api("POST", `/jobs/${iron.job.id}/postprocess`, { band_structure: true, band_path: "GAMMA 0 0 0" });
    assert.equal(asked.status, 200, JSON.stringify(asked.body));
    const refused = await finished(2);
    assert.match(refused.job.message, /^after the calculation had ended, the band structure was not made: the band structure: /);
    assert.deepEqual(refused.job.bands_options, ["-atom", "1", "-part", "d"]);
    assert.deepEqual(refused.end, before.end);
    await page.reload();
    await page.getByText("The calculation itself is as it was.").waitFor();
    assert.deepEqual((await api("GET", `/jobs/${iron.job.id}/bands`)).body, bands);
    // only a calculation that has converged can be asked
    const open = (await api("GET", "/jobs")).body.find((j) => !j.can_post_process && j.job.state !== "running" && j.job.state !== "queued");
    if (open !== undefined) assert.equal((await api("POST", `/jobs/${open.job.id}/postprocess`, { density_of_states: true })).status, 400);
  });

  await step("optical spectra: the silicon calculation is asked for them afterwards, the iron one too, and what the real engine wrote is drawn", async () => {
    const silicon = (await api("GET", "/jobs")).body.find((j) => j.job.name === "si bands");
    assert.equal(silicon.can_post_process, true);
    const before = (await api("GET", `/jobs/${silicon.job.id}`)).body;
    const bands = (await api("GET", `/jobs/${silicon.job.id}/bands`)).body;
    assert.equal((await api("GET", `/jobs/${silicon.job.id}/optics`)).status, 404);
    await page.goto(`${base}/#/jobs/${silicon.job.id}`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "si bands" }).waitFor();
    assert.equal(await page.getByRole("tab", { name: "Optical spectra" }).count(), 0);
    await page.getByRole("button", { name: "Bands, densities of states, optical spectra" }).click();
    await dialog.getByLabel("Optical spectra").selectOption({ label: "Yes" });
    // the number of k-points is not assumed
    await dialog.getByRole("button", { name: "Start" }).click();
    await dialog.getByText("The number of k-points is needed.").waitFor();
    await dialog.getByLabel(/k-points of the optical spectra/).fill("300");
    await dialog.getByLabel("States of the optical spectra up to").fill("2");
    await dialog.getByRole("button", { name: "Start" }).click();
    const finished = async (id, runs) => {
      for (let n = 0; n < 1200; n += 1) {
        const now = (await api("GET", `/jobs/${id}`)).body;
        if (now.job.post_runs === runs && now.job.state === "completed") return now;
        await new Promise((resolve) => setTimeout(resolve, 250));
      }
      throw new Error("the job does not come back");
    };
    const after = await finished(silicon.job.id, (silicon.job.post_runs ?? 0) + 1);
    assert.equal(after.job.message, "");
    assert.deepEqual(after.job.optics_options, ["-numk", "300", "-de", "2"]);
    assert.deepEqual(after.iteration_records, before.iteration_records);
    assert.deepEqual(after.end, before.end);
    await page.getByRole("tab", { name: "Optical spectra" }).click();
    await page.getByRole("img", { name: /^Dielectric function, imaginary part, xx = yy = zz: / }).waitFor();
    const optics = (await api("GET", `/jobs/${silicon.job.id}/optics`)).body;
    assert.deepEqual([optics.kpoints, optics.metal, optics.intraband, optics.broadening_ev, optics.shift_ev], [300, false, false, 0.1, 0]);
    assert.equal(optics.components.length, 1);
    const [only] = optics.components;
    assert.deepEqual(only.members, ["xx", "yy", "zz"]);
    // silicon in the local density approximation, far from converged in k: a gap below 1 eV, a static constant
    // above 10, no absorption below the gap but for the broadening, and its strongest absorption between 3 and 5 eV
    assert.ok(optics.gap_ev > 0.3 && optics.gap_ev < 1.0, `gap ${optics.gap_ev} eV`);
    assert.ok(only.static > 10 && only.static < 20, `static dielectric constant ${only.static}`);
    const peak = optics.energies_ev[only.epsilon_im.indexOf(Math.max(...only.epsilon_im))];
    assert.ok(peak > 3 && peak < 5, `strongest absorption at ${peak} eV`);
    assert.ok(optics.sum_rule_electrons > 5 && optics.sum_rule_electrons < 8, `sum rule ${optics.sum_rule_electrons}`);
    await page.getByText(/on 300 k-points in the whole Brillouin zone/).waitFor();
    await page.getByText(/Static dielectric constant of the electrons, xx = yy = zz/).waitFor();
    assert.equal(await page.getByRole("note").count(), 0);
    await page.getByLabel("Spectrum shown").selectOption({ label: "Reflectivity" });
    await page.getByRole("img", { name: /^Reflectivity, xx = yy = zz: / }).waitFor();
    // the band structure the calculation had is as it was, and the files of the k-mesh of the cycle are back
    assert.deepEqual((await api("GET", `/jobs/${silicon.job.id}/bands`)).body, bands);
    const files = (await api("GET", `/jobs/${silicon.job.id}/files`)).body.map((f) => f.name);
    for (const name of ["case.vector", "case.energy", "case.klist", "case.joint", "case.epsilon", "case.sigmak", "case.absorp", "case.eloss", "case.refraction", "case.reflectivity", "case.sumrules", "case.optics.json"]) assert.ok(files.includes(name), name);
    assert.deepEqual(files.filter((name) => name.endsWith(".of_the_mesh")), []);

    // iron, a metal with two spins: the spectra of the transitions between the bands, and the page says what is missing
    const iron = (await api("GET", "/jobs")).body.find((j) => j.job.name === "iron");
    const asked = await api("POST", `/jobs/${iron.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_above_fermi_ry: 2 });
    assert.equal(asked.status, 200, JSON.stringify(asked.body));
    const metal = await finished(iron.job.id, (iron.job.post_runs ?? 0) + 1);
    assert.equal(metal.job.message, "");
    const spectra = (await api("GET", `/jobs/${iron.job.id}/optics`)).body;
    assert.deepEqual([spectra.metal, spectra.intraband, spectra.gap_ev, spectra.components[0].static], [true, false, null, null]);
    assert.equal(spectra.spins.length, 2);
    await page.goto(`${base}/#/jobs/${iron.job.id}`);
    await page.reload();
    await page.getByRole("tab", { name: "Optical spectra" }).click();
    await page.getByRole("img", { name: /^Dielectric function, imaginary part, / }).waitFor();
    await page.getByText(/the Drude term of the electrons at the Fermi energy is not in them/).waitFor();
    // the plasma frequency is calculated: iron, both spins, a few eV on this small mesh
    const [first] = spectra.components;
    assert.ok(first.plasma_frequency_ev > 3 && first.plasma_frequency_ev < 12, `plasma frequency ${first.plasma_frequency_ev} eV`);
    // summed on a finer mesh of its own, with the bands between the k-points from k.p: the page names the mesh
    const mesh = spectra.plasma_frequency_mesh;
    assert.ok(mesh && mesh.refinement > 1 && mesh.kpoints > 300 && mesh.rms_difference_at_neighbours_ry > 0, JSON.stringify(mesh));
    assert.ok(spectra.spins.every((spin) => spin.plasma_frequency_squared_on_the_mesh_ev2[0] > 0 && spin.plasma_frequency_squared_ev2[0] > 0));
    await page.getByText("Mesh of the plasma frequency").waitFor();
    await page.getByText(new RegExp(`${mesh.kpoints} k-points \\(${mesh.divisions.join(" × ")}\\), bands between the 300 k-points from k·p`)).waitFor();
    await page.getByText(/Plasma frequency of the electrons at the Fermi energy, xx = yy = zz/).waitFor();
    // with a damping the Drude term is added, with the same plasma frequency, and the metal reflects
    const drude = await api("POST", `/jobs/${iron.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_above_fermi_ry: 2, optics_drude_ev: 0.1 });
    assert.equal(drude.status, 200, JSON.stringify(drude.body));
    await finished(iron.job.id, (iron.job.post_runs ?? 0) + 2);
    const added = (await api("GET", `/jobs/${iron.job.id}/optics`)).body;
    assert.deepEqual([added.metal, added.intraband, added.drude_damping_ev], [true, true, 0.1]);
    assert.equal(added.components[0].plasma_frequency_ev, first.plasma_frequency_ev);
    assert.ok(
      added.components[0].reflectivity[0] > 0.95 && added.components[0].reflectivity[0] > first.reflectivity[0],
      `the reflectivity at low energy is ${added.components[0].reflectivity[0]} with the Drude term, ${first.reflectivity[0]} without`,
    );
    assert.ok(added.components[0].epsilon_re[0] < -100, `real part at low energy ${added.components[0].epsilon_re[0]}`);
    await page.reload();
    await page.getByRole("tab", { name: "Optical spectra" }).click();
    await page.getByText(/the damping of 0\.1 eV\s+was given and is not a result/).waitFor();
    // a shift of the transitions is refused for a metal: the job stays completed and says why
    const shifted = await api("POST", `/jobs/${iron.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_above_fermi_ry: 2, optics_shift_ev: 1 });
    assert.equal(shifted.status, 200, JSON.stringify(shifted.body));
    const refused = await finished(iron.job.id, (iron.job.post_runs ?? 0) + 3);
    assert.match(refused.job.message, /the optical spectra were not made: the optical spectra: -shift moves the transitions across a gap/);
    assert.deepEqual((await api("GET", `/jobs/${iron.job.id}/optics`)).body, added);
    // and the Drude term for a crystal with a gap
    const gap = await api("POST", `/jobs/${silicon.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_above_fermi_ry: 2, optics_drude_ev: 0.1 });
    assert.equal(gap.status, 200, JSON.stringify(gap.body));
    const kept = await finished(silicon.job.id, (silicon.job.post_runs ?? 0) + 2);
    assert.match(kept.job.message, /the optical spectra were not made: the optical spectra: -drude adds the term of the electrons at the Fermi energy/);
    assert.deepEqual((await api("GET", `/jobs/${silicon.job.id}/optics`)).body, optics);
    assert.equal((await api("POST", `/jobs/${iron.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_drude_ev: 0.1, optics_shift_ev: 1 })).status, 400);
    // the transitions on a mesh twice as fine, with the bands and matrix elements between the k-points from k.p
    const twice = await api("POST", `/jobs/${silicon.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_above_fermi_ry: 2, optics_finer: 2 });
    assert.equal(twice.status, 200, JSON.stringify(twice.body));
    assert.equal((await finished(silicon.job.id, (silicon.job.post_runs ?? 0) + 3)).job.message, "");
    const refined = (await api("GET", `/jobs/${silicon.job.id}/optics`)).body;
    const wider = refined.transitions_mesh;
    assert.ok(wider && wider.refinement === 2 && wider.kpoints > 8 * 200 && wider.rms_difference_at_neighbours_ry > 0, JSON.stringify(wider));
    assert.deepEqual([refined.kpoints, refined.metal, refined.irreducible_kpoints], [300, false, optics.irreducible_kpoints]);
    // the same crystal on more points: the static constant moves, and stays that of silicon
    assert.ok(refined.components[0].static > 10 && refined.components[0].static < 20 && refined.components[0].static !== only.static, `static dielectric constant ${refined.components[0].static}`);
    await page.goto(`${base}/#/jobs/${silicon.job.id}`);
    await page.reload();
    await page.getByRole("tab", { name: "Optical spectra" }).click();
    await page.getByText("Mesh of the transitions").waitFor();
    await page.getByText(new RegExp(`${wider.kpoints} k-points \\(${wider.divisions.join(" × ")}\\), bands and matrix elements between the 300 k-points from k·p`)).waitFor();
    assert.equal((await api("POST", `/jobs/${silicon.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_finer: 1 })).status, 400);
    // settings out of range do not reach the engine
    assert.equal((await api("POST", `/jobs/${iron.job.id}/postprocess`, { optical_spectra: true })).status, 400);
    assert.equal((await api("POST", `/jobs/${iron.job.id}/postprocess`, { optical_spectra: true, optics_kpoints: 300, optics_broadening_ev: 9 })).status, 400);
  });

  await step("a volume optimization: the real engine runs the series, fits the equation of state and ends at its minimum", async () => {
    await api("POST", "/projects", { name: "Silicon volume" });
    const start = async (name, range) => {
      await page.goto(`${base}/#/jobs`);
      await page.reload();
      await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
      await page.getByRole("button", { name: "New calculation" }).first().click();
      await dialog.getByLabel("Project").selectOption({ label: "Silicon volume" });
      await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/reference/si/si.struct"));
      await dialog.getByText(/si\.struct \(/).waitFor();
      await dialog.getByLabel("Name").fill(name);
      await dialog.getByLabel("Kind of calculation").selectOption({ label: "Volume optimization: equation of state" });
      await dialog.getByLabel("Range of the volume (± %)").fill(range);
      await dialog.getByLabel("Number of volumes").fill("4");
      await dialog.getByLabel("k-points in the whole Brillouin zone").fill("10");
      await dialog.getByLabel("Energy convergence (Ry)").fill("0.00001");
      await dialog.getByRole("button", { name: "Start calculation" }).click();
      await page.getByRole("heading", { level: 1, name }).waitFor();
      const job = (await api("GET", "/jobs")).body.find((j) => j.job.name === name);
      for (let n = 0; n < 1600; n += 1) {
        const now = (await api("GET", `/jobs/${job.job.id}`)).body;
        if (now.job.state !== "running" && now.job.state !== "queued") return now;
        await new Promise((resolve) => setTimeout(resolve, 250));
      }
      throw new Error("the series does not end");
    };
    // spheres of 2.1 bohr overlap when the volume shrinks by 30 per cent: refused before the first cycle, in the engine's words
    const refused = await start("si too small", "30");
    assert.equal(refused.job.state, "failed");
    assert.match(refused.job.message, /with the volume changed by -30 per cent the spheres of atoms 1 and 1 overlap/);
    assert.deepEqual([refused.iterations, refused.volume_records.length, refused.eos], [0, 0, null]);
    await page.getByText(/with the volume changed by -30 per cent the spheres of atoms/).first().waitFor();

    // -12, -4, 4, 12 per cent, then the fitted minimum (on this coarse mesh near +10.6 per cent)
    const done = await start("si volume", "12");
    assert.deepEqual([done.job.state, done.result, done.volumes], ["completed", "converged", 5]);
    assert.deepEqual(done.job.volume_options, ["-volumes", "-12,-4,4,12", "-eos", "3", "-refine", "1", "-vtol", "0.1"]);
    assert.deepEqual(done.volume_records.map((v) => [v.number, v.state, v.refinement]), [[1, "finished", false], [2, "finished", false], [3, "finished", false], [4, "finished", false], [5, "finished", true]]);
    const eos = done.eos;
    assert.deepEqual([eos.order, eos.final, eos.bracketed, eos.settled, eos.points.length, eos.curve.length], [3, true, true, true, 5, 61]);
    assert.ok(eos.volume > 290 && eos.volume < 310 && eos.bulk_modulus_gpa > 50 && eos.bulk_modulus_gpa < 110, JSON.stringify(eos));
    assert.ok(Math.abs(done.volume_records[4].change_percent - eos.change_percent) < 0.1);
    // every iteration belongs to a volume, and the energy of the job is the one of the last volume
    assert.ok(done.iteration_records.every((r) => r.volume >= 1 && r.volume <= 5));
    assert.equal(done.end.energy, done.volume_records[4].energy_text);
    // the page opens on the equation of state: the plot, the parameters as the engine gave them, the volumes
    await page.reload();
    await page.getByRole("tab", { name: "Equation of state", selected: true }).waitFor();
    await page.getByRole("img", { name: new RegExp(`Total energy against volume: 5 calculated volumes and the fitted Birch-Murnaghan curve with its minimum at ${eos.volume.toFixed(3).replace(".", "\\.")} cubic bohr`) }).waitFor();
    await page.getByText(`${eos.bulk_modulus_gpa.toFixed(2)} GPa`).waitFor();
    await page.getByText(`${eos.energy.toFixed(6)} Ry`).waitFor();
    assert.equal(await page.locator(".eos__point").count(), 5);
    const rows = page.getByRole("table", { name: "Volumes of the series" }).getByRole("row");
    assert.equal(await rows.count(), 6);
    await rows.nth(5).getByText("converged (at the fitted minimum)").waitFor();
    assert.equal(await page.getByText(/The volume calculated last is not the minimum/).count(), 0);
    // the export is the table of the engine
    const [download] = await Promise.all([page.waitForEvent("download"), page.getByRole("button", { name: "Export volumes and fit (CSV)" }).click()]);
    const csv = readFileSync(await download.path(), "utf8").split("\n");
    assert.equal(csv[4], "change_percent,volume_bohr3,energy_Ry,curve_minus_energy_Ry,pressure_GPa");
    assert.equal(csv.length, 11);
    assert.equal(csv[5].split(",")[1], String(eos.points[0].volume));
    // the files of the series are among the files of the job
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.outputeos", exact: true }).click();
    await page.getByLabel("Content of case.outputeos").getByText(/Equation of state: Birch-Murnaghan, order 3/).waitFor();
  });

  await step("a cell shape optimization: the real engine runs a series of ratios c/a of hcp magnesium, fits the polynomial and ends at its minimum; a cubic lattice is refused", async () => {
    await api("POST", "/projects", { name: "Cell shape" });
    const start = async (name, file, fill) => {
      await page.goto(`${base}/#/jobs`);
      await page.reload();
      await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
      await page.getByRole("button", { name: "New calculation" }).first().click();
      await dialog.getByLabel("Project").selectOption({ label: "Cell shape" });
      await dialog.locator("input[type=file]").setInputFiles(join(here, file));
      await dialog.getByText(/\.struct \(/).waitFor();
      await dialog.getByLabel("Name").fill(name);
      await dialog.getByLabel("Kind of calculation").selectOption({ label: "Cell shape optimization: c/a at constant volume" });
      await dialog.getByLabel("Range of c/a (± %)").fill("4");
      await dialog.getByLabel("Number of ratios").fill("3");
      await dialog.getByLabel("Energy convergence (Ry)").fill("0.00001");
      await fill();
      await dialog.getByRole("button", { name: "Start calculation" }).click();
      await page.getByRole("heading", { level: 1, name }).waitFor();
      const job = (await api("GET", "/jobs")).body.find((j) => j.job.name === name);
      for (let n = 0; n < 1600; n += 1) {
        const now = (await api("GET", `/jobs/${job.job.id}`)).body;
        if (now.job.state !== "running" && now.job.state !== "queued") return now;
        await new Promise((resolve) => setTimeout(resolve, 250));
      }
      throw new Error("the series does not end");
    };
    // silicon: the struct file has the operations of a cubic lattice, which another ratio would not have
    const cubic = await start("si shape", "../../validation/reference/si/si.struct", async () => {
      await dialog.getByLabel("k-points in the whole Brillouin zone").fill("10");
    });
    assert.equal(cubic.job.state, "failed");
    assert.match(cubic.job.message, /-coa: a = b = c/);
    assert.deepEqual([cubic.iterations, cubic.volume_records.length, cubic.shape], [0, 0, null]);
    await page.getByText(/-coa: a = b = c/).first().waitFor();

    // magnesium: -4, 0, 4 per cent, then the minimum of the parabola through the three energies
    const done = await start("mg shape", "../../validation/golden/optimize_mg/mg.struct", async () => {
      await dialog.getByLabel("k-points in the whole Brillouin zone").fill("100");
      await dialog.getByLabel("Broadening (Ry)").fill("0.008");
    });
    assert.deepEqual([done.job.state, done.result], ["completed", "converged"]);
    assert.deepEqual(done.job.volume_options, ["-coa", "-4,0,4", "-refine", "1", "-ctol", "0.1"]);
    assert.equal(done.eos, null);
    const records = done.volume_records;
    assert.ok(records.length === 3 || records.length === 4, String(records.length));
    assert.ok(records.every((r) => r.vary === "ratio" && r.state === "finished"));
    const given = 9.8464 / 6.0649;
    records.slice(0, 3).forEach((r, n) => {
      assert.equal(r.change_percent, [-4, 0, 4][n]);
      assert.ok(Math.abs(r.ratio - given * (1 + r.change_percent / 100)) < 1e-6);
      // the volume is that of the structure given at every ratio
      assert.ok(Math.abs(r.volume / records[0].volume - 1) < 1e-6);
    });
    assert.ok(records[1].energy < records[0].energy && records[1].energy < records[2].energy);
    const fit = done.shape;
    assert.deepEqual([fit.final, fit.bracketed, fit.points.length, fit.curve.length], [true, true, records.length, 61]);
    // c/a of the structure as the engine holds it: in single precision, as x optimize does
    assert.ok(Math.abs(fit.initial_ratio - given) < 1e-6);
    assert.ok(Math.abs(fit.change_percent) < 2 && Math.abs(fit.ratio - fit.initial_ratio * (1 + fit.change_percent / 100)) < 1e-9, `${fit.change_percent} ${fit.ratio}`);
    assert.ok(Math.abs(fit.lattice[2] / fit.lattice[0] - fit.ratio) < 1e-9);
    assert.ok(done.iteration_records.every((r) => r.volume >= 1 && r.volume <= records.length));
    // the page opens on the fit: the plot, the ratio as the engine gave it, the ratios of the series
    await page.reload();
    await page.getByRole("tab", { name: "Cell shape (c/a)", selected: true }).waitFor();
    assert.equal(await page.getByRole("tab", { name: "Equation of state" }).count(), 0);
    await page.getByRole("img", { name: new RegExp(`Total energy against the change of c/a: ${records.length} calculated ratios and the fitted polynomial with its minimum at c/a ${fit.ratio.toFixed(5).replace(".", "\\.")}`) }).waitFor();
    await page.getByText(`${fit.energy.toFixed(6)} Ry`).waitFor();
    assert.equal(await page.locator(".eos__point").count(), records.length);
    const rows = page.getByRole("table", { name: "Ratios of the series" }).getByRole("row");
    assert.equal(await rows.count(), records.length + 1);
    await rows.nth(1).getByText(records[0].ratio.toFixed(6)).waitFor();
    const [download] = await Promise.all([page.waitForEvent("download"), page.getByRole("button", { name: "Export ratios and fit (CSV)" }).click()]);
    const csv = readFileSync(await download.path(), "utf8").split("\n");
    assert.equal(csv[5], "change_percent,c_over_a,volume_bohr3,energy_Ry,curve_minus_energy_Ry");
    assert.equal(csv[6].split(",")[3], String(fit.points[0].energy));
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.outputcoa", exact: true }).click();
    await page.getByLabel("Content of case.outputcoa").getByText(/Energy against c\/a at constant volume/).waitFor();
  });

  await step("volume and c/a together: the real engine runs three volumes at three ratios of hcp magnesium, fits the harmonic surface and ends at its minimum", async () => {
    await api("POST", "/projects", { name: "Volume and shape" });
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Volume and shape" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/golden/optimize_mg/mg.struct"));
    await dialog.getByText(/\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("mg grid");
    await dialog.getByLabel("Kind of calculation").selectOption({ label: "Volume and cell shape optimization: every volume at every c/a" });
    assert.equal(await dialog.getByLabel("Birch–Murnaghan form").count(), 0);
    await dialog.getByLabel("Range of the volume (± %)").fill("4");
    await dialog.getByLabel("Number of volumes").fill("3");
    await dialog.getByLabel("Range of c/a (± %)").fill("4");
    await dialog.getByLabel("Number of ratios").fill("3");
    await dialog.getByText(/^9 whole cycles/).waitFor();
    await dialog.getByLabel("Energy convergence (Ry)").fill("0.00001");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("100");
    await dialog.getByLabel("Broadening (Ry)").fill("0.008");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "mg grid" }).waitFor();
    const job = (await api("GET", "/jobs")).body.find((j) => j.job.name === "mg grid");
    let done = null;
    for (let n = 0; n < 2400 && done === null; n += 1) {
      const now = (await api("GET", `/jobs/${job.job.id}`)).body;
      if (now.job.state !== "running" && now.job.state !== "queued") done = now;
      else await new Promise((resolve) => setTimeout(resolve, 250));
    }
    assert.ok(done !== null, "the grid does not end");
    assert.deepEqual([done.job.state, done.result], ["completed", "converged"]);
    assert.deepEqual(done.job.volume_options, ["-volumes", "-4,0,4", "-coa", "-4,0,4", "-refine", "1", "-vtol", "0.1", "-ctol", "0.1"]);
    assert.deepEqual([done.eos, done.shape], [null, null]);
    const records = done.volume_records;
    assert.equal(records.length, 10);
    assert.ok(records.every((r) => r.vary === "both" && r.state === "finished"));
    // volume outer, ratio inner; the ratio changes at constant volume and the volume at constant ratio
    assert.deepEqual(records.slice(0, 9).map((r) => [r.change_percent, r.ratio_change_percent]), [-4, 0, 4].flatMap((v) => [-4, 0, 4].map((c) => [v, c])));
    assert.ok(Math.abs(records[0].volume / records[2].volume - 1) < 1e-6 && Math.abs(records[0].ratio / records[6].ratio - 1) < 1e-6);
    assert.ok(Math.abs(records[8].volume / records[4].volume - 1.04) < 1e-5 && Math.abs(records[8].ratio / records[4].ratio - 1.04) < 1e-6);
    const fit = done.surface;
    assert.deepEqual([fit.final, fit.minimum, fit.bracketed, fit.overdetermined, fit.points.length, fit.grid.energies.length, fit.grid.energies[0].length], [true, true, true, true, 10, 25, 25]);
    assert.ok(fit.eigenvalues[0] > 0 && fit.eigenvalues[1] >= fit.eigenvalues[0]);
    // what the surface says, from its own parameters: the energy at every point less the calculated one
    const [x2, x4, x6] = fit.curvatures;
    for (const point of fit.points) {
      const [da, dc] = [point.lattice[0] - fit.stationary_lattice[0], point.lattice[2] - fit.stationary_lattice[2]];
      const energy = fit.stationary_energy + x2 * da * da + x4 * dc * dc + x6 * da * dc;
      assert.ok(Math.abs(energy - point.energy - point.difference) < 1e-9, `${energy - point.energy} ${point.difference}`);
    }
    assert.ok(Math.abs(fit.lattice[2] / fit.lattice[0] - fit.ratio) < 1e-9 && Math.abs(fit.lattice[0] - 6.05) < 0.05);
    // the refinement was calculated at the minimum of the surface of the grid
    assert.equal(records[9].refinement, true);
    assert.ok(Math.abs(records[9].change_percent - fit.change_percent) < 0.5 && Math.abs(records[9].ratio_change_percent - fit.ratio_change_percent) < 0.5);
    // the page opens on the surface
    await page.reload();
    await page.getByRole("tab", { name: "Volume and c/a", selected: true }).waitFor();
    assert.equal(await page.getByRole("tab", { name: "Equation of state" }).count(), 0);
    await page.getByRole("img", { name: new RegExp(`10 calculated points and the fitted harmonic surface with its minimum at ${fit.volume.toFixed(3).replace(".", "\\.")} cubic bohr and c/a ${fit.ratio.toFixed(5).replace(".", "\\.")}`) }).waitFor();
    await page.getByText(`${fit.energy.toFixed(6)} Ry`).waitFor();
    assert.equal(await page.locator(".eos__point").count(), 10);
    assert.equal(await page.locator(".surface__cell").count(), 625);
    const rows = page.getByRole("table", { name: "Points of the grid" }).getByRole("row");
    assert.equal(await rows.count(), 11);
    await rows.nth(1).getByText(records[0].lattice[2].toFixed(6)).waitFor();
    const [download] = await Promise.all([page.waitForEvent("download"), page.getByRole("button", { name: "Export points and fit (CSV)" }).click()]);
    const csv = readFileSync(await download.path(), "utf8").split("\n");
    assert.equal(csv[5], "volume_change_percent,ratio_change_percent,a_bohr,c_bohr,c_over_a,volume_bohr3,energy_Ry,surface_minus_energy_Ry");
    assert.equal(csv[6].split(",")[6], String(fit.points[0].energy));
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.outputvc", exact: true }).click();
    await page.getByLabel("Content of case.outputvc").getByText(/harmonic surface/).waitFor();
  });

  await step("a position optimization: the real engine moves two atoms until the forces are below the threshold, and the page shows every geometry", async () => {
    await api("POST", "/projects", { name: "SiGe positions" });
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "SiGe positions" });
    // zincblende SiGe with both atoms moved along the diagonal: forces of 125 mRy/bohr at the start
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/golden/forces_sige/sige.struct"));
    await dialog.getByText(/sige\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("sige positions");
    await dialog.getByLabel("Kind of calculation").selectOption({ label: "Atomic position optimization: forces below a threshold" });
    assert.equal(await dialog.getByLabel("Force threshold (eV/Å)").inputValue(), "0.05");
    await dialog.getByLabel("Force threshold (eV/Å)").fill("0.03");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("60");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "sige positions" }).waitFor();
    // a job of this kind opens on its geometries, also while it runs
    await page.getByRole("tab", { name: "Position optimization", selected: true }).waitFor();
    const job = (await api("GET", "/jobs")).body.find((j) => j.job.name === "sige positions");
    let done = null;
    for (let n = 0; n < 2400 && done === null; n += 1) {
      const now = (await api("GET", `/jobs/${job.job.id}`)).body;
      if (now.job.state !== "running" && now.job.state !== "queued") done = now;
      else await new Promise((resolve) => setTimeout(resolve, 250));
    }
    assert.ok(done !== null, "the optimization does not end");
    assert.deepEqual([done.job.state, done.result], ["completed", "converged"], done.job.message);
    // 0.03 eV/Å reach the engine as 1.1668 mRy/bohr
    assert.deepEqual(done.job.position_options, ["-positions", "bfgs", "-fmax", "1.1668", "-steps", "40", "-maxstep", "0.2"]);
    const geometries = done.geometry_records;
    assert.ok(geometries.length >= 3 && geometries.length <= 8 && done.geometries === geometries.length, JSON.stringify(geometries.map((g) => g.largest_force)));
    assert.ok(geometries.every((g) => g.state === "finished"));
    // the forces as the engine calculated them, and what the optimization is judged by with no atom held: the
    // forces less their mean over the atoms of the cell, which is recorded and shown
    const size = (f) => Math.hypot(f[0], f[1], f[2]);
    assert.ok(Math.abs(Math.max(...geometries[0].forces.map(size)) - 124.731654) < 1e-4 && geometries[0].converged === false);
    const net = geometries[0].net_force;
    assert.ok(size(net) > 0 && size(net) < 0.5, JSON.stringify(net));
    // its length is recorded, and it is not larger than the threshold: the engine raises no warning, the page shows none
    assert.ok(Math.abs(geometries[0].net_force_size - size(net)) < 1e-12 && geometries[0].net_force_large === false);
    const followed = Math.max(...geometries[0].forces.map((f) => size([f[0] - net[0], f[1] - net[1], f[2] - net[2]])));
    assert.ok(Math.abs(geometries[0].largest_force - followed) < 1e-9);
    const last = geometries.at(-1);
    assert.ok(last.converged && last.largest_force_ev_angstrom < 0.03 && last.energy < geometries[0].energy - 0.019);
    const relaxation = done.relaxation;
    assert.deepEqual([relaxation.converged, relaxation.geometries, relaxation.method, relaxation.fixed], [true, geometries.length, "bfgs", []]);
    // the minimum is zincblende: the atoms a quarter of the diagonal apart
    for (const axis of [0, 1, 2]) {
      const apart = (((relaxation.positions[0][axis] - relaxation.positions[1][axis]) % 1) + 1) % 1;
      assert.ok(Math.abs(apart - 0.25) < 5e-4, JSON.stringify(relaxation.positions));
    }
    // every iteration belongs to a geometry; the last one of each printed total forces
    assert.ok(done.iteration_records.every((r) => r.geometry >= 1 && r.geometry <= geometries.length));
    assert.equal(done.iteration_records.at(-1).total_forces, true);
    assert.equal(done.iteration_records[0].total_forces, false);
    assert.equal(done.end.energy, last.energy_text);
    // the page: force history, facts, the table, the positions
    await page.reload();
    await page.getByRole("tab", { name: "Position optimization", selected: true }).waitFor();
    await page.getByRole("img", { name: new RegExp(`Largest force per geometry, logarithmic scale: ${geometries.length} geometries, the last at ${last.largest_force_ev_angstrom.toFixed(4).replace(".", "\\.")} eV/Å, threshold 0\\.0300 eV/Å`) }).waitFor();
    await page.getByText("The forces are below the threshold: the positions are optimized.").waitFor();
    await page.getByText("Mean force on all atoms, not followed").waitFor();
    await page.getByText(`${last.net_force.map((value) => value.toFixed(3)).join(", ")} mRy/bohr`).waitFor();
    // the warning of a mean force larger than the threshold is on the page exactly when the engine raised it
    assert.equal(await page.getByText(/The mean force on all atoms .* is larger than the threshold/).count(), last.net_force_large ? 1 : 0);
    assert.equal(await page.locator(".eos__point").count(), geometries.length);
    const rows = page.getByRole("table", { name: "Geometries of the optimization" }).getByRole("row");
    assert.equal(await rows.count(), geometries.length + 1);
    await rows.nth(1).getByText("-4778.18738151").waitFor();
    await rows.nth(geometries.length).getByText("forces below the threshold").waitFor();
    assert.equal(await page.getByRole("table", { name: "Atomic positions of the last geometry" }).getByRole("row").count(), 3);
    const [download] = await Promise.all([page.waitForEvent("download"), page.getByRole("button", { name: "Export geometries (CSV)" }).click()]);
    const csv = readFileSync(await download.path(), "utf8").split("\n");
    assert.equal(csv[1], "geometry,energy_Ry,largest_force_mRy_per_bohr,largest_force_eV_per_angstrom,largest_step_bohr,below_threshold");
    assert.equal(csv.length, geometries.length + 3);
    assert.ok(csv[2].startsWith("1,-4778.18738151,") && csv[geometries.length + 1].endsWith(",yes"));
    // the iterations show the forces and say which are partial
    await page.getByRole("tab", { name: "Convergence" }).click();
    const iterations = page.getByRole("table", { name: "SCF iterations" });
    await iterations.getByRole("columnheader", { name: "Largest force (eV/Å)" }).waitFor();
    assert.ok((await iterations.getByText("(partial)").count()) > 0);
    // the table of the engine and the struct file it started from are among the files
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.outputmin", exact: true }).click();
    await page.getByLabel("Content of case.outputmin").getByText(/the forces are below the threshold/).waitFor();
    await page.getByRole("button", { name: "case_start.struct", exact: true }).waitFor();
  });

  await step("Hubbard U: nickel with an orbital potential on its d shell runs in the real engine as runsp_lapw -orb of WIEN2k", async () => {
    await api("POST", "/projects", { name: "Nickel U" });
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Nickel U" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/golden/hubbard_ni/ni.struct"));
    await dialog.getByText(/ni\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("nickel u");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("200");
    // without spin polarization the dialog refuses, and no value of U is filled in
    await dialog.getByLabel("Hubbard U (LDA+U)").selectOption({ label: "Yes: orbital potential on the shells named below" });
    assert.equal(await dialog.getByLabel("U 1 (eV)").inputValue(), "");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await dialog.getByText("Hubbard U needs a spin-polarized calculation: choose it under Magnetism.").waitFor();
    await dialog.getByLabel("Magnetism").selectOption({ label: "Spin-polarized (collinear)" });
    await dialog.getByText("Shell 1: name the element (such as Ni) or the number of the atom.").waitFor();
    // U = 0.50 Ry and J = 0.07 Ry, the values of the golden files, in eV
    await dialog.getByLabel("Atom 1").fill("Ni");
    await dialog.getByLabel("U 1 (eV)").fill("6.802846561497");
    await dialog.getByLabel("J 1 (eV)").fill("0.95239851860958");
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "nickel u" }).waitFor();
    await page.getByText(/Converged after \d+ iterations/).waitFor({ timeout: 300000 });
    const job = (await api("GET", "/jobs")).body.find((j) => j.job.name === "nickel u");
    assert.deepEqual(job.job.hubbard_options, ["-hubbard", "Ni:d:6.802846561497:0.95239851860958", "-dc", "fll"]);
    await page.getByText("Ni d: U = 6.802846561497 eV, J = 0.95239851860958 eV (double counting: fully localized limit)").waitFor();
    // the first four iterations are those of the original from the same start (validation/compare_orb.py)
    const detail = (await api("GET", `/jobs/${job.job.id}`)).body;
    const golden = readFileSync(join(here, "../../validation/golden/hubbard_ni/runsp_lapw_orb.txt"), "utf8")
      .split("\n")
      .filter((line) => line.startsWith(":ENE"))
      .map((line) => line.split("=")[1].trim());
    assert.equal(golden.length, 4);
    assert.deepEqual(detail.iteration_records.slice(0, 4).map((record) => record.energy), golden);
    assert.equal(detail.end.result, "converged");
    // what the engine wrote for the orbital potential, U and J in Ry
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "case.inorb", exact: true }).click();
    await page.getByLabel("Content of case.inorb").getByText(/0\.500000 0\.070000\s+U J \(Ry\)/).waitFor();
    await page.getByRole("button", { name: "case.vorbup", exact: true }).waitFor();
    await page.getByRole("button", { name: "case.dmatup", exact: true }).waitFor();
  });

  await step("phonons: silicon with one displaced cell runs in the real engine with Phonopy, and the page shows what Phonopy made of the forces", async () => {
    const found = (await api("GET", "/system/phonopy")).body;
    if (found.available !== true) {
      // Phonopy is not part of WienX: without it the dialog must refuse, and nothing else can be checked here
      console.log(`     NOT TESTED: no phonon calculation ran (${found.message})`);
      await page.goto(`${base}/#/jobs`);
      await page.reload();
      await page.getByRole("button", { name: "New calculation" }).first().click();
      await dialog.getByLabel("Kind of calculation").selectOption("phonons");
      await dialog.getByText(/Phonopy was not found/).first().waitFor();
      await dialog.getByRole("button", { name: "Cancel" }).click();
      return;
    }
    await api("POST", "/projects", { name: "Silicon phonons" });
    await page.goto(`${base}/#/jobs`);
    await page.reload();
    await page.getByRole("heading", { level: 1, name: "Job Manager" }).waitFor();
    await page.getByRole("button", { name: "New calculation" }).first().click();
    await dialog.getByLabel("Project").selectOption({ label: "Silicon phonons" });
    await dialog.locator("input[type=file]").setInputFiles(join(here, "../../validation/reference/si/si.struct"));
    await dialog.getByText(/si\.struct \(/).waitFor();
    await dialog.getByLabel("Name").fill("silicon phonons");
    await dialog.getByLabel("Kind of calculation").selectOption("phonons");
    await dialog.getByText(new RegExp(`Phonopy ${found.version.replaceAll(".", "\\.")} found`)).waitFor();
    // the cubic cell of 8 atoms itself: the smallest calculation that has the modes at the zone centre
    await dialog.getByRole("button", { name: "1 × 1 × 1" }).click();
    // two displaced cells at the same time are allowed; this supercell has one, so it runs as before
    await dialog.getByLabel("Displaced cells at the same time").fill("2");
    await dialog.getByLabel("Reduction of the sphere radii").fill("3");
    await dialog.getByLabel("k-points in the whole Brillouin zone").fill("200");
    await dialog.getByLabel("Energy convergence").fill("0.00001");
    // Raman activities as well: two more cells, each with its dielectric tensor (30 k-points: quick, not converged)
    await dialog.getByLabel("Raman activities").selectOption({ label: "From the dielectric tensor of displaced cells" });
    await dialog.getByLabel(/k-points of the Raman activities/).fill("30");
    await dialog.getByLabel("States of the Raman activities up to").fill("2");
    // a band structure does not go with it
    await dialog.getByLabel("Band structure").selectOption({ label: "After the cycle has converged" });
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await dialog.getByText(/A phonon calculation ends in a displaced supercell/).waitFor();
    await dialog.getByLabel("Band structure").selectOption({ label: "No" });
    await dialog.getByRole("button", { name: "Start calculation" }).click();
    await page.getByRole("heading", { level: 1, name: "silicon phonons" }).waitFor();
    await page.getByText("Phonons from 3 displaced cells").waitFor({ timeout: 900000 });
    const job = (await api("GET", "/jobs")).body.find((j) => j.job.name === "silicon phonons");
    assert.deepEqual(job.job.phonon_options, ["-phonons", "1,1,1", "-displacement", "0.01", "-qmesh", "16,16,16", "-tmax", "1000", "-at-once", "2", "-raman", "30", "-raman-de", "2"]);
    assert.equal(job.can_post_process, false);
    const detail = (await api("GET", `/jobs/${job.job.id}`)).body;
    assert.equal(detail.phonopy.displacements, 3);
    assert.deepEqual(detail.phonopy.unit_cells_for, { born_charges: false, raman: true });
    assert.equal(detail.displacement_records.length, 3);
    assert.deepEqual(detail.displacement_records.map((record) => [record.state, record.kind]), [["finished", undefined], ["finished", "raman"], ["finished", "raman"]]);
    assert.equal(detail.displacement_records[0].forces, undefined);
    // what the engine wrote: the optical mode of silicon (measured 15.53 THz), named and Raman-allowed
    const result = (await api("GET", `/jobs/${job.job.id}/phonons`)).body;
    assert.equal(result.born_charges, false);
    assert.deepEqual(result.intensities, { infrared: false, raman: true });
    assert.equal(result.gamma.infrared, undefined);
    // the Raman activities: the optical mode alone, with the off-diagonal elements only, as its symmetry wants
    const active = result.gamma.raman.lines.filter((line) => !line.acoustic);
    assert.equal(active.length, 1);
    assert.deepEqual(active[0].modes, [3, 4, 5]);
    const d = Math.abs(result.raman.atoms[0].derivative[0][1][2]);
    assert.ok(d > 1 && Math.abs(active[0].activity - (126 * d * d) / 28.0855) < 1e-6 * active[0].activity, `activity ${active[0].activity}, derivative ${d}`);
    assert.ok(active[0].squares[0][0] < 1e-8 * active[0].squares[0][1]);
    assert.equal(result.imaginary, false);
    assert.ok(Math.abs(result.gamma.frequencies[5] - 15.45) < 0.05, `optical mode ${result.gamma.frequencies[5]} THz`);
    assert.ok(Math.abs(result.gamma.frequencies[0]) < 1e-3);
    await page.getByRole("img", { name: "Phonon dispersion: 6 branches along the path, frequencies in THz" }).waitFor();
    const modes = page.getByRole("table", { name: "Modes at the zone centre", exact: true });
    await modes.getByText("T2g").waitFor();
    await modes.getByText(result.gamma.sets[1].frequency.toFixed(3)).waitFor();
    assert.equal(await modes.getByText("allowed", { exact: true }).count(), 1);
    await page.getByText(/Raman activities are given below; infrared intensities need Born effective charges/).waitFor();
    const activities = page.getByRole("table", { name: "Raman activities of the modes at the zone centre" });
    await activities.getByText("T2g").waitFor();
    await activities.getByText(active[0].activity.toFixed(3)).waitFor();
    await page.getByText(/Made from 2 displaced unit cells with 30 k-points, states up to 2 Ry/).waitFor();
    await page.getByLabel("Unit of the frequencies").selectOption("cm-1");
    await modes.getByText((result.gamma.sets[1].frequency * 33.3564095198152).toFixed(1)).waitFor();
    assert.equal(await page.getByRole("button", { name: "Bands, densities of states, optical spectra" }).count(), 0);
    // the Raman line drawn with a width: the engine adds up Lorentzians whose area is the activity
    await page.getByRole("img", { name: /^Raman spectrum: \d+ lines of width 5\.0 cm⁻¹$/ }).waitFor();
    assert.equal(await page.getByRole("img", { name: /^Infrared spectrum/ }).count(), 0);
    await page.getByLabel(/Width of the lines/).fill("10");
    await page.getByRole("button", { name: "Draw", exact: true }).click();
    await page.getByRole("img", { name: /^Raman spectrum: \d+ lines of width 10\.0 cm⁻¹$/ }).waitFor();
    await page.getByLabel(/Light of the Raman experiment/).fill("532");
    await page.getByRole("button", { name: "Draw", exact: true }).click();
    await page.getByText(/Intensity of the Stokes lines for light of 532 nm at 300 K/).first().waitFor();
    const drawn = (await api("POST", `/jobs/${job.job.id}/phonons/spectra`, { width_thz: 0.3 })).body;
    assert.equal(drawn.infrared, undefined);
    assert.equal(drawn.raman.quantity, "activity");
    const top = drawn.raman.spectrum.indexOf(Math.max(...drawn.raman.spectrum));
    assert.ok(Math.abs(drawn.frequencies[top] - result.gamma.frequencies[5]) < 0.05, `the line is drawn at ${drawn.frequencies[top]} THz`);
    // the area under the curve is the activity (the tails beyond the range drawn are missing: a few per cent)
    const step = drawn.frequencies[1] - drawn.frequencies[0];
    const area = drawn.raman.spectrum.reduce((sum, value) => sum + value, 0) * step;
    assert.ok(area > 0.9 * active[0].activity && area <= 1.001 * active[0].activity, `area ${area}, activity ${active[0].activity}`);
    assert.equal((await api("POST", `/jobs/${job.job.id}/phonons/spectra`, { width_thz: 0.3, laser_nm: 5 })).status, 400);
    await page.getByRole("tab", { name: "Files" }).click();
    await page.getByRole("button", { name: "FORCE_SETS", exact: true }).waitFor();
    await page.getByRole("button", { name: "case_displacement_001.struct", exact: true }).waitFor();
  });

  assert.deepEqual(errors, [], "uncaught errors in the page");
  console.log(`\n${steps.length} steps passed`);
} catch (e) {
  failed = true;
  console.error(`FAILED after ${steps.length} steps:`, e);
} finally {
  await browser?.close();
  server.kill();
  rmSync(home, { recursive: true, force: true });
}
process.exit(failed ? 1 : 0);
