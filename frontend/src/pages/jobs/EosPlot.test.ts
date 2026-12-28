import { describe, expect, it } from "vitest";
import type { EquationOfState } from "../../types/api";
import { curveLine, eosCsv } from "./EosPlot";

const EOS: EquationOfState = {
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
  settled: true,
  tolerance_percent: 0.1,
  final: true,
  points: [
    { change_percent: -3, volume: 262.10253, energy: -1160.1362312, difference: -1.2e-7, pressure_gpa: 5.41 },
    { change_percent: 0, volume: 270.20882, energy: -1160.13834589, difference: 1.7e-7, pressure_gpa: 2.29 },
  ],
  curve: [
    [260, -1160.135],
    [270, -1160.138],
  ],
};

describe("the equation of state of a job", () => {
  it("is exported with the numbers of the engine, unrounded", () => {
    const lines = eosCsv(EOS).split("\n");
    expect(lines[0]).toBe("# Birch-Murnaghan equation of state, order 3");
    expect(lines[1]).toBe("# V0 = 276.9573 bohr^3, E0 = -1160.138865 Ry, B0 = 89.4862 GPa, B0' = 3.5448");
    expect(lines[4]).toBe("change_percent,volume_bohr3,energy_Ry,curve_minus_energy_Ry,pressure_GPa");
    expect(lines[5]).toBe("-3,262.10253,-1160.1362312,-1.2e-7,5.41");
    expect(lines).toHaveLength(8);
  });

  it("draws the curve through the points the engine gave", () => {
    expect(curveLine(EOS.curve, (volume) => volume - 260, (energy) => (energy + 1160.138) * 1000)).toBe("M0.0,3.0L10.0,0.0");
  });
});
