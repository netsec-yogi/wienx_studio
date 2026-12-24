// @vitest-environment jsdom
import * as THREE from "three";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import { replicateSites } from "../../lib/geometry";
import type { Mat3, Site, Vec3 } from "../../types/api";
import { SceneContent, type SceneInput } from "./scene";

const CUBIC: Mat3 = [[4, 0, 0], [0, 4, 0], [0, 0, 4]];
const SITES: Site[] = [
  { label: "Na1", element: "Na", fractional: [0, 0, 0] },
  { label: "Cl1", element: "Cl", fractional: [0.5, 0.5, 0.5] },
];

function input(repeat: Vec3, overrides: Partial<SceneInput> = {}): SceneInput {
  return {
    vectors: CUBIC,
    repeat,
    atoms: replicateSites(SITES, CUBIC, repeat),
    bonds: [],
    radii: [0.7, 0.5],
    colors: ["#ab5cf2", "#1ff01f"],
    selection: new Set<number>(),
    lineColor: "#333333",
    gridColor: "#999999",
    selectionColor: "#0b62d6",
    ...overrides,
  };
}

function count(content: SceneContent, predicate: (object: THREE.Object3D) => boolean): number {
  let total = 0;
  content.root.traverse((object) => {
    if (predicate(object)) total += 1;
  });
  return total;
}

const isSphere = (object: THREE.Object3D) => object instanceof THREE.Mesh && object.geometry instanceof THREE.SphereGeometry;
const isCylinder = (object: THREE.Object3D) =>
  object instanceof THREE.Mesh && object.geometry instanceof THREE.CylinderGeometry && !(object.parent instanceof THREE.ArrowHelper);

describe("SceneContent", () => {
  let content: SceneContent | null = null;
  beforeEach(() => {
    // jsdom has no 2D canvas; the scene must then simply leave the axis labels out.
    vi.spyOn(HTMLCanvasElement.prototype, "getContext").mockReturnValue(null);
  });
  afterEach(() => {
    content?.dispose();
    content = null;
  });

  it("draws one sphere per replicated atom at its Cartesian position, scaled to its radius", () => {
    content = new SceneContent();
    content.update(input([2, 1, 1]));
    expect(content.atomCount).toBe(4);
    expect(count(content, isSphere)).toBe(4);
    const positions: string[] = [];
    content.root.traverse((object) => {
      if (isSphere(object)) positions.push(`${object.position.toArray().join(",")}@${object.scale.x}`);
    });
    expect(positions.sort()).toEqual(["0,0,0@0.7", "2,2,2@0.5", "4,0,0@0.7", "6,2,2@0.5"]);
  });

  it("draws the cell edges, the replica grid only when replicated, and three lattice arrows", () => {
    content = new SceneContent();
    content.update(input([1, 1, 1]));
    expect(count(content, (object) => object instanceof THREE.LineSegments && !(object.parent instanceof THREE.ArrowHelper))).toBe(1);
    expect(count(content, (object) => object instanceof THREE.ArrowHelper)).toBe(3);
    content.update(input([2, 2, 1]));
    expect(count(content, (object) => object instanceof THREE.LineSegments && !(object.parent instanceof THREE.ArrowHelper))).toBe(2);
    expect(count(content, (object) => object instanceof THREE.ArrowHelper)).toBe(3);
  });

  it("adds an outline for every drawn copy of a selected site", () => {
    content = new SceneContent();
    content.update(input([2, 1, 1], { selection: new Set([1]) }));
    expect(count(content, isSphere)).toBe(4 + 2);
    expect(content.atomCount).toBe(4);
  });

  it("draws a stick between bonded atoms, centred between them and as long as their distance", () => {
    content = new SceneContent();
    content.update(input([1, 1, 1], { bonds: [{ from: 0, to: 1 }] }));
    const sticks: THREE.Object3D[] = [];
    content.root.traverse((object) => {
      if (isCylinder(object)) sticks.push(object);
    });
    expect(sticks).toHaveLength(1);
    expect(sticks[0]?.position.toArray()).toEqual([1, 1, 1]);
    expect(sticks[0]?.scale.y).toBeCloseTo(Math.sqrt(12), 12);
  });

  it("picks the atom a ray points at and nothing where there is none", () => {
    content = new SceneContent();
    content.update(input([1, 1, 1]));
    content.root.updateMatrixWorld(true);
    const raycaster = new THREE.Raycaster();
    raycaster.set(new THREE.Vector3(2, 2, 20), new THREE.Vector3(0, 0, -1));
    expect(content.pick(raycaster)).toBe(1);
    raycaster.set(new THREE.Vector3(0.1, 0, 20), new THREE.Vector3(0, 0, -1));
    expect(content.pick(raycaster)).toBe(0);
    raycaster.set(new THREE.Vector3(3.5, 0.5, 20), new THREE.Vector3(0, 0, -1));
    expect(content.pick(raycaster)).toBeNull();
  });

  it("replaces the previous content on update", () => {
    content = new SceneContent();
    content.update(input([3, 3, 3]));
    expect(content.atomCount).toBe(54);
    content.update(input([1, 1, 1]));
    expect(content.atomCount).toBe(2);
    expect(count(content, isSphere)).toBe(2);
  });
});
