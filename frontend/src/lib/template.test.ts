import { describe, expect, it } from "vitest";
import { BLANK, fieldsOf } from "./template";

describe("the fields of a new calculation from the settings of another", () => {
  it("leaves empty what the settings do not name, and keeps the proposals of parts that are not asked for", () => {
    const fields = fieldsOf({});
    // not named then: the engine chose, and chooses again
    expect([fields.energyLimit, fields.iterations, fields.kpoints, fields.rkmax]).toEqual(["", "", "", ""]);
    expect([fields.kind, fields.symmetry, fields.radii, fields.spin, fields.hubbard]).toEqual(["scf", null, "file", "no", "no"]);
    // no volumes and no phonons were asked for: their fields show what a blank dialog proposes
    expect([fields.volumeRange, fields.supercell, fields.forceLimit]).toEqual([BLANK.volumeRange, BLANK.supercell, BLANK.forceLimit]);
    expect(fields.spheres.manual || fields.spheres.nn).toBe(false);
  });

  it("reads the kind of the calculation, the symmetry and the radii by hand", () => {
    expect(fieldsOf({ volume_optimization: { range_percent: 5, points: 5 } }).kind).toBe("volume");
    expect(fieldsOf({ volume_optimization: { range_percent: 5, points: 5 }, position_optimization: {} }).kind).toBe("volume_positions");
    expect(fieldsOf({ position_optimization: { fixed_atoms: [2, 4] } }).fixedAtoms).toBe("2,4");
    const shape = fieldsOf({ shape_optimization: { range_percent: 3, points: 7, refinements: 2 } });
    expect([shape.kind, shape.shapeRange, shape.shapePoints, shape.refinements, shape.shapeTolerance]).toEqual(["shape", "3", "7", "2", BLANK.shapeTolerance]);
    expect(fieldsOf({ shape_optimization: { range_percent: 3, points: 7 }, position_optimization: {} }).kind).toBe("shape_positions");
    expect(fieldsOf({ volume_optimization: { range_percent: 4, points: 3 }, shape_optimization: { range_percent: 2, points: 5 }, position_optimization: {} }).kind).toBe("volume_shape_positions");
    // both series: a grid
    const grid = fieldsOf({ volume_optimization: { range_percent: 4, points: 3, tolerance_percent: 0.2 }, shape_optimization: { range_percent: 2, points: 5 } });
    expect([grid.kind, grid.volumeRange, grid.volumePoints, grid.volumeTolerance, grid.shapeRange, grid.shapePoints]).toEqual(["volume_shape", "4", "3", "0.2", "2", "5"]);
    expect(fieldsOf({ phonons: { supercell: [2, 2, 1] } }).supercell).toEqual(["2", "2", "1"]);
    expect(fieldsOf({ find_symmetry: false }).symmetry).toBe("given");
    expect(fieldsOf({ find_symmetry: true }).symmetry).toBe("find");
    expect(fieldsOf({ find_symmetry: true, symmetry_tolerance: "0.002" }).symmetry).toBe("find3");
    const spheres = fieldsOf({ radii: [{ atom: 1, element: "Ti", radius: "1.95" }, { atom: 2, element: "O", radius: "1.70" }], nn_factor: "2.5" }).spheres;
    expect(spheres).toMatchObject({ manual: true, same: false, rows: { 1: "1.95", 2: "1.70" }, rowsFor: "1:Ti,2:O", nn: true, factor: "2.5", check: null, accepted: null });
    expect(fieldsOf({ hubbard: { shells: [{ atom: 2, shell: "f", u_ev: 5 }] } }).shells).toEqual([{ atom: "2", shell: "f", u: "5", j: "" }]);
  });
});
