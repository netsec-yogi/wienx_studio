import { describe, expect, it } from "vitest";
import type { SphereAtom, SpheresPreview } from "../types/api";
import { NO_SPHERES, atomsKey, checkKey, describeRadii, factorError, optionOf, radiusError, rowStatus, rowsOf, spheresError, spheresSettings, type SpheresChoice } from "./spheres";

const atom = (number: number, element: string, rmt: number, estimate: number): SphereAtom => ({
  atom: number,
  name: element,
  element,
  atomic_number: 1,
  multiplicity: 1,
  rmt,
  estimate,
  by_hand: false,
  nearest: null,
  coordination: 0,
  neighbours: [],
  status: "valid",
  messages: [],
});
const ATOMS = [atom(1, "Ti", 1.9, 1.95), atom(2, "O", 1.7, 1.72)];
const preview = (valid: boolean): SpheresPreview => ({ factor: 2, atoms: ATOMS, overlaps: [], warnings: [], valid, lattice: "P", regrouped: false, radii_from: "file", symmetry_searched: false, command: "x nn", output: "" });

describe("sphere radii by hand", () => {
  it("checks a radius as the backend does", () => {
    expect(radiusError("2.10", 1)).toBeNull();
    expect(radiusError("", 1)).toBe("A radius is needed.");
    expect(radiusError("2,1", 1)).toBe("Not a number.");
    expect(radiusError("-2", 1)).toBe("Not a number.");
    expect(radiusError("0.2", 1)).toBe("Must be between 0.3 and 5 bohr.");
    expect(radiusError("2.5", 1)).toBeNull();
    expect(radiusError("2.5", 2)).toBe("The precisions 2 and 3 take at most 2.35 bohr.");
    expect(factorError("2")).toBeNull();
    expect(factorError("0.5")).toBe("The factor must be a number from 1 to 10.");
    expect(factorError("")).toBe("The factor is needed.");
  });

  it("starts the rows from the radii of the engine and sends every atom with its element", () => {
    expect(rowsOf(ATOMS, "rmt")).toEqual({ 1: "1.9", 2: "1.7" });
    expect(rowsOf(ATOMS, "estimate")).toEqual({ 1: "1.95", 2: "1.72" });
    const choice: SpheresChoice = { ...NO_SPHERES, manual: true, rows: { 1: " 2.0 ", 2: "1.6" }, rowsFor: atomsKey(ATOMS), listed: { key: "s", result: preview(true), error: null } };
    expect(spheresSettings(choice)).toEqual({ radii: [{ atom: 1, element: "Ti", radius: "2.0" }, { atom: 2, element: "O", radius: "1.6" }] });
    expect(spheresSettings({ ...choice, manual: false, nn: true, factor: "3" })).toEqual({ nn_factor: "3" });
    expect(spheresSettings(NO_SPHERES)).toEqual({});
  });

  it("lets a calculation start only with radii that nn found valid and the user accepted", () => {
    expect(spheresError(NO_SPHERES, "s", 1, "")).toBeNull();
    const typed: SpheresChoice = { ...NO_SPHERES, manual: true, rows: { 1: "2.0", 2: "1.6" }, rowsFor: atomsKey(ATOMS), listed: { key: "s", result: preview(true), error: null } };
    expect(spheresError({ ...typed, listed: null }, "s", 1, "")).toMatch(/not listed yet/);
    expect(spheresError(typed, "other structure", 1, "")).toMatch(/not listed yet/);
    expect(spheresError({ ...typed, rowsFor: "1:Si" }, "s", 1, "")).toMatch(/typed for other atoms/);
    expect(spheresError(typed, "s", 1, "3")).toMatch(/do not go together/);
    expect(spheresError({ ...typed, rows: { 1: "2.0", 2: "x" } }, "s", 1, "")).toBe("The radius of atom 2 (O) is not valid.");
    expect(spheresError(typed, "s", 1, "")).toMatch(/^Run X nn/);
    const key = checkKey("s", typed);
    expect(spheresError({ ...typed, check: { key, result: preview(false), error: null } }, "s", 1, "")).toMatch(/^Spheres overlap/);
    const checked = { ...typed, check: { key, result: preview(true), error: null } };
    expect(spheresError(checked, "s", 1, "")).toMatch(/^Accept the radii/);
    expect(spheresError({ ...checked, accepted: key }, "s", 1, "")).toBeNull();
    // a radius changed afterwards: the check and the acceptance are for other radii
    expect(spheresError({ ...checked, accepted: key, rows: { 1: "2.1", 2: "1.6" } }, "s", 1, "")).toMatch(/^Run X nn/);
    expect(spheresError({ ...NO_SPHERES, nn: true, factor: "0" }, "s", 1, "")).toBe("The factor of X nn is not valid.");
  });

  it("tells the status of a row from the number typed and from what nn found", () => {
    const [titanium] = ATOMS;
    if (titanium === undefined) throw new Error("no atom");
    expect(rowStatus(titanium, "1.9", 1, undefined).status).toBe("unchecked");
    expect(rowStatus(titanium, "1.2", 1, undefined).status).toBe("warning");
    expect(rowStatus(titanium, "9", 1, undefined).status).toBe("invalid");
    expect(rowStatus(titanium, "1.9", 1, titanium).status).toBe("valid");
    expect(rowStatus(titanium, "1.9", 1, { ...titanium, status: "invalid", messages: ["overlaps"] })).toEqual({ status: "invalid", messages: ["overlaps"] });
  });

  it("reads the radii of a calculation from the options of its initialisation", () => {
    const options = ["-prec", "1", "-rmt", "1:Si:2.10,2:O:1.60", "-nn", "2.5"];
    expect(describeRadii(options)).toBe("atom 1 (Si) 2.10 bohr, atom 2 (O) 1.60 bohr");
    expect(optionOf(options, "-nn")).toBe("2.5");
    expect(describeRadii(["-prec", "1"])).toBeNull();
  });
});
