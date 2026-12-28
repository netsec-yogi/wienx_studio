import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { boundingSphere, cellEdges, latticeGrid, type DisplayAtom, type DisplayBond, type Segment } from "../../lib/geometry";
import { pointsInBox } from "../../lib/selection";
import type { Mat3, Vec3 } from "../../types/api";

export interface SceneInput {
  vectors: Mat3;
  repeat: Vec3;
  atoms: readonly DisplayAtom[];
  bonds: readonly DisplayBond[];
  /** Drawn sphere radius per site (Å). */
  radii: readonly number[];
  /** CSS colour per site. */
  colors: readonly string[];
  selection: ReadonlySet<number>;
  lineColor: string;
  gridColor: string;
  selectionColor: string;
}

export type Projection = "perspective" | "orthographic";

const AXES: readonly { name: string; color: string }[] = [
  { name: "a", color: "#c8432b" },
  { name: "b", color: "#2e8f4a" },
  { name: "c", color: "#2c68c9" },
];
const BOND_RADIUS = 0.07;
const BOND_COLOR = "#8a8f98";
const Y_AXIS = new THREE.Vector3(0, 1, 0);

function vector(p: Vec3): THREE.Vector3 {
  return new THREE.Vector3(p[0], p[1], p[2]);
}

function lines(segments: readonly Segment[], color: string, opacity: number): THREE.LineSegments {
  const positions = new Float32Array(segments.length * 6);
  segments.forEach(([from, to], index) => {
    positions.set(from, index * 6);
    positions.set(to, index * 6 + 3);
  });
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute("position", new THREE.BufferAttribute(positions, 3));
  const material = new THREE.LineBasicMaterial({ color, transparent: opacity < 1, opacity });
  return new THREE.LineSegments(geometry, material);
}

/** A text label that always faces the camera; null where no 2D canvas is available. */
function labelSprite(text: string, color: string, size: number): THREE.Sprite | null {
  const canvas = document.createElement("canvas");
  canvas.width = 96;
  canvas.height = 96;
  let context: CanvasRenderingContext2D | null;
  try {
    context = canvas.getContext("2d");
  } catch {
    context = null;
  }
  if (context === null) return null;
  context.font = "italic 600 72px Georgia, 'Times New Roman', serif";
  context.textAlign = "center";
  context.textBaseline = "middle";
  context.fillStyle = color;
  context.fillText(text, 48, 50);
  const texture = new THREE.CanvasTexture(canvas);
  texture.colorSpace = THREE.SRGBColorSpace;
  const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ map: texture, depthTest: false, transparent: true }));
  sprite.scale.setScalar(size);
  sprite.renderOrder = 10;
  return sprite;
}

function disposeObject(object: THREE.Object3D, shared: ReadonlySet<THREE.BufferGeometry>): void {
  object.traverse((child) => {
    if (child instanceof THREE.Mesh || child instanceof THREE.LineSegments || child instanceof THREE.Line || child instanceof THREE.Sprite) {
      const geometry = child.geometry as THREE.BufferGeometry;
      if (!shared.has(geometry)) geometry.dispose();
      const materials = (Array.isArray(child.material) ? child.material : [child.material]) as THREE.Material[];
      for (const material of materials) {
        if (material instanceof THREE.SpriteMaterial) material.map?.dispose();
        material.dispose();
      }
    }
  });
}

/** The drawable objects of one structure: cell, lattice vectors, atoms, bonds, selection. */
export class SceneContent {
  readonly root = new THREE.Group();
  private readonly sphere = new THREE.SphereGeometry(1, 28, 18);
  private readonly cylinder = new THREE.CylinderGeometry(1, 1, 1, 12, 1, true);
  private readonly shared: ReadonlySet<THREE.BufferGeometry> = new Set<THREE.BufferGeometry>([this.sphere, this.cylinder]);
  private atomMeshes: THREE.Mesh[] = [];

  update(input: SceneInput): void {
    this.clear();
    const { radius } = boundingSphere(input.vectors, input.repeat);
    const extent = Math.max(radius, 1);

    if (input.repeat.some((count) => count > 1)) this.root.add(lines(latticeGrid(input.vectors, input.repeat), input.gridColor, 0.55));
    this.root.add(lines(cellEdges(input.vectors), input.lineColor, 1));
    this.addLatticeVectors(input.vectors, extent);
    this.addAtoms(input);
    this.addBonds(input);
  }

  /** Index into the drawn atoms of the atom under the ray, or null. */
  pick(raycaster: THREE.Raycaster): number | null {
    const hit = raycaster.intersectObjects(this.atomMeshes, false)[0];
    if (hit === undefined) return null;
    const index = this.atomMeshes.findIndex((mesh) => mesh === hit.object);
    return index === -1 ? null : index;
  }

  get atomCount(): number {
    return this.atomMeshes.length;
  }

  /** Centres of the drawn atoms, in the order of the input. */
  centres(): THREE.Vector3[] {
    return this.atomMeshes.map((mesh) => mesh.position.clone());
  }

  dispose(): void {
    this.clear();
    this.sphere.dispose();
    this.cylinder.dispose();
  }

  private clear(): void {
    disposeObject(this.root, this.shared);
    this.root.clear();
    this.atomMeshes = [];
  }

  private addLatticeVectors(vectors: Mat3, extent: number): void {
    const origin = new THREE.Vector3(0, 0, 0);
    vectors.forEach((row, index) => {
      const axis = AXES[index];
      const direction = vector(row);
      const length = direction.length();
      if (axis === undefined || length < 1e-9) return;
      const head = Math.min(length * 0.25, extent * 0.09);
      const arrow = new THREE.ArrowHelper(direction.clone().normalize(), origin, length, axis.color, head, head * 0.45);
      this.root.add(arrow);
      const label = labelSprite(axis.name, axis.color, extent * 0.14);
      if (label !== null) {
        label.position.copy(direction).multiplyScalar(1 + (extent * 0.08) / length);
        this.root.add(label);
      }
    });
  }

  private addAtoms(input: SceneInput): void {
    const materials = new Map<string, THREE.MeshStandardMaterial>();
    const halo = new THREE.MeshBasicMaterial({ color: input.selectionColor, side: THREE.BackSide });
    let haloUsed = false;
    for (const atom of input.atoms) {
      const color = input.colors[atom.site] ?? "#ff1493";
      let material = materials.get(color);
      if (material === undefined) {
        material = new THREE.MeshStandardMaterial({ color, roughness: 0.45, metalness: 0.05 });
        materials.set(color, material);
      }
      const radius = input.radii[atom.site] ?? 0.6;
      const mesh = new THREE.Mesh(this.sphere, material);
      mesh.position.set(...atom.position);
      mesh.scale.setScalar(radius);
      this.root.add(mesh);
      this.atomMeshes.push(mesh);
      if (input.selection.has(atom.site)) {
        const outline = new THREE.Mesh(this.sphere, halo);
        outline.position.copy(mesh.position);
        outline.scale.setScalar(radius * 1.22 + 0.04);
        this.root.add(outline);
        haloUsed = true;
      }
    }
    if (!haloUsed) halo.dispose();
  }

  private addBonds(input: SceneInput): void {
    if (input.bonds.length === 0) return;
    const material = new THREE.MeshStandardMaterial({ color: BOND_COLOR, roughness: 0.6, metalness: 0 });
    for (const bond of input.bonds) {
      const from = input.atoms[bond.from];
      const to = input.atoms[bond.to];
      if (from === undefined || to === undefined) continue;
      const start = vector(from.position);
      const direction = vector(to.position).sub(start);
      const length = direction.length();
      if (length < 1e-9) continue;
      const mesh = new THREE.Mesh(this.cylinder, material);
      mesh.position.copy(start).addScaledVector(direction, 0.5);
      mesh.scale.set(BOND_RADIUS, length, BOND_RADIUS);
      mesh.quaternion.setFromUnitVectors(Y_AXIS, direction.normalize());
      this.root.add(mesh);
    }
  }
}

export interface ViewportCallbacks {
  /** Drawn-atom index under the pointer with the pointer position relative to the canvas, or null. */
  onHover: (atom: number | null, x: number, y: number) => void;
  /** Drawn-atom index that was clicked, or null for a click on empty space, with the modifier keys held. */
  onPick: (atom: number | null, keys: PointerKeys) => void;
  /** While a box is drawn: its two corners relative to the canvas; null when it ends. */
  onBoxChange?: (box: Box | null) => void;
  /** Drawn-atom indices inside a finished box. */
  onBox?: (atoms: number[], keys: PointerKeys) => void;
}

export interface PointerKeys {
  ctrlKey: boolean;
  metaKey: boolean;
  shiftKey: boolean;
}

export interface Box {
  from: { x: number; y: number };
  to: { x: number; y: number };
}

function keysOf(event: PointerEvent): PointerKeys {
  return { ctrlKey: event.ctrlKey, metaKey: event.metaKey, shiftKey: event.shiftKey };
}

const FOV = 35;
const HALF_FOV_TAN = Math.tan(THREE.MathUtils.degToRad(FOV / 2));
const VIEW_DIRECTION = new THREE.Vector3(0.9, -1.5, 0.75).normalize();
const CLICK_SLOP = 4;

/** WebGL renderer, the two cameras and orbit controls around a SceneContent. Renders on demand only. */
export class ViewportController {
  private readonly renderer: THREE.WebGLRenderer;
  private readonly scene = new THREE.Scene();
  private readonly content = new SceneContent();
  private readonly perspective = new THREE.PerspectiveCamera(FOV, 1, 0.1, 1000);
  private readonly orthographic = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.01, 1000);
  private readonly raycaster = new THREE.Raycaster();
  private readonly light = new THREE.DirectionalLight(0xffffff, 2.2);
  private camera: THREE.PerspectiveCamera | THREE.OrthographicCamera = this.perspective;
  private controls: OrbitControls;
  private frame: number | null = null;
  private center = new THREE.Vector3();
  private radius = 1;
  private framed: string | null = null;
  private aspect = 1;
  private pointerDown: { x: number; y: number } | null = null;
  private boxMode = false;
  private boxFrom: { x: number; y: number } | null = null;

  constructor(
    private readonly canvas: HTMLCanvasElement,
    private readonly callbacks: ViewportCallbacks,
  ) {
    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: false });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));

    for (const camera of [this.perspective, this.orthographic]) {
      camera.up.set(0, 0, 1);
      this.scene.add(camera);
    }
    // A single head light that travels with whichever camera is active.
    this.light.position.set(-0.4, 0.6, 1);
    this.light.target.position.set(0, 0, -1);
    this.attachLight();
    this.scene.add(new THREE.AmbientLight(0xffffff, 1.1));
    this.scene.add(this.content.root);

    this.controls = this.createControls();
    canvas.addEventListener("pointermove", this.handlePointerMove);
    canvas.addEventListener("pointerdown", this.handlePointerDown);
    canvas.addEventListener("pointerup", this.handlePointerUp);
    canvas.addEventListener("pointerleave", this.handlePointerLeave);
  }

  setInput(input: SceneInput): void {
    this.content.update(input);
    const sphere = boundingSphere(input.vectors, input.repeat);
    const margin = Math.max(0, ...input.radii);
    const key = JSON.stringify([sphere.center, sphere.radius]);
    this.center = vector(sphere.center);
    this.radius = Math.max(sphere.radius + margin, 1);
    // The camera is re-framed only when the drawn block of cells changes, not when an atom moves.
    if (key !== this.framed) {
      this.framed = key;
      this.resetCamera();
    } else {
      this.requestRender();
    }
  }

  /** In box mode a drag with the left button draws a selection box and the camera stays where it is. */
  setBoxMode(on: boolean): void {
    this.boxMode = on;
    this.controls.enabled = !on;
    if (!on && this.boxFrom !== null) {
      this.boxFrom = null;
      this.callbacks.onBoxChange?.(null);
    }
  }

  setBackground(color: string): void {
    this.scene.background = new THREE.Color(color);
    this.requestRender();
  }

  setProjection(projection: Projection): void {
    const next = projection === "perspective" ? this.perspective : this.orthographic;
    if (next === this.camera) return;
    const target = this.controls.target.clone();
    const offset = this.camera.position.clone().sub(target);
    if (next === this.orthographic) {
      // Keep the apparent size: the frustum height seen at the target stays the same.
      const visibleHalfHeight = offset.length() * HALF_FOV_TAN;
      this.orthographic.zoom = this.orthographicHalfHeight() / Math.max(visibleHalfHeight, 1e-6);
      this.orthographic.position.copy(target).add(offset.normalize().multiplyScalar(this.radius * 6));
    } else {
      const visibleHalfHeight = this.orthographicHalfHeight() / this.orthographic.zoom;
      this.perspective.position.copy(target).add(offset.normalize().multiplyScalar(visibleHalfHeight / HALF_FOV_TAN));
    }
    next.quaternion.copy(this.camera.quaternion);
    this.camera = next;
    this.attachLight();
    this.controls.dispose();
    this.controls = this.createControls();
    this.controls.target.copy(target);
    this.updateProjection();
    this.controls.update();
    this.requestRender();
  }

  resetCamera(): void {
    const distance = (this.orthographicHalfHeight() / Math.sin(THREE.MathUtils.degToRad(FOV / 2))) * 1.08;
    this.perspective.position.copy(this.center).addScaledVector(VIEW_DIRECTION, distance);
    this.orthographic.position.copy(this.center).addScaledVector(VIEW_DIRECTION, this.radius * 6);
    this.orthographic.zoom = 1 / 1.08;
    this.controls.target.copy(this.center);
    this.updateProjection();
    this.controls.update();
    this.requestRender();
  }

  resize(width: number, height: number): void {
    if (width <= 0 || height <= 0) return;
    this.aspect = width / height;
    this.renderer.setSize(width, height, false);
    this.updateProjection();
    this.requestRender();
  }

  /** PNG of the current view as a data URL. */
  screenshot(): string {
    this.renderer.render(this.scene, this.camera);
    return this.canvas.toDataURL("image/png");
  }

  dispose(): void {
    if (this.frame !== null) cancelAnimationFrame(this.frame);
    this.canvas.removeEventListener("pointermove", this.handlePointerMove);
    this.canvas.removeEventListener("pointerdown", this.handlePointerDown);
    this.canvas.removeEventListener("pointerup", this.handlePointerUp);
    this.canvas.removeEventListener("pointerleave", this.handlePointerLeave);
    this.controls.dispose();
    this.content.dispose();
    this.renderer.dispose();
  }

  private createControls(): OrbitControls {
    const controls = new OrbitControls(this.camera, this.canvas);
    controls.enableDamping = false;
    controls.zoomToCursor = true;
    controls.listenToKeyEvents(this.canvas);
    controls.addEventListener("change", this.requestRender);
    controls.enabled = !this.boxMode;
    return controls;
  }

  private attachLight(): void {
    this.camera.add(this.light);
    this.camera.add(this.light.target);
  }

  /** Half the frustum height at zoom 1; a view taller than wide must still fit the cells horizontally. */
  private orthographicHalfHeight(): number {
    return this.aspect >= 1 ? this.radius : this.radius / this.aspect;
  }

  private updateProjection(): void {
    const far = this.radius * 40;
    this.perspective.aspect = this.aspect;
    this.perspective.near = Math.max(this.radius / 200, 0.01);
    this.perspective.far = far;
    this.perspective.updateProjectionMatrix();
    const halfHeight = this.orthographicHalfHeight();
    this.orthographic.top = halfHeight;
    this.orthographic.bottom = -halfHeight;
    this.orthographic.left = -halfHeight * this.aspect;
    this.orthographic.right = halfHeight * this.aspect;
    this.orthographic.near = 0.01;
    this.orthographic.far = far;
    this.orthographic.updateProjectionMatrix();
  }

  private readonly requestRender = (): void => {
    if (this.frame !== null) return;
    this.frame = requestAnimationFrame(() => {
      this.frame = null;
      this.renderer.render(this.scene, this.camera);
    });
  };

  private atomAt(event: PointerEvent): { atom: number | null; x: number; y: number } {
    const bounds = this.canvas.getBoundingClientRect();
    const x = event.clientX - bounds.left;
    const y = event.clientY - bounds.top;
    const pointer = new THREE.Vector2((x / bounds.width) * 2 - 1, -(y / bounds.height) * 2 + 1);
    this.camera.updateMatrixWorld();
    this.raycaster.setFromCamera(pointer, this.camera);
    return { atom: this.content.pick(this.raycaster), x, y };
  }

  private local(event: PointerEvent): { x: number; y: number } {
    const bounds = this.canvas.getBoundingClientRect();
    return { x: event.clientX - bounds.left, y: event.clientY - bounds.top };
  }

  /** Drawn atoms whose centres are seen inside the box. */
  private atomsInBox(from: { x: number; y: number }, to: { x: number; y: number }): number[] {
    const bounds = this.canvas.getBoundingClientRect();
    this.camera.updateMatrixWorld();
    const points = this.content.centres().map((centre) => {
      const seen = centre.project(this.camera);
      // behind the camera or beyond the far plane
      if (seen.z < -1 || seen.z > 1) return null;
      return { x: ((seen.x + 1) / 2) * bounds.width, y: ((1 - seen.y) / 2) * bounds.height };
    });
    return pointsInBox(points, from, to);
  }

  private readonly handlePointerMove = (event: PointerEvent): void => {
    if (this.boxFrom !== null) {
      this.callbacks.onHover(null, 0, 0);
      this.callbacks.onBoxChange?.({ from: this.boxFrom, to: this.local(event) });
      return;
    }
    if (event.buttons !== 0) {
      this.callbacks.onHover(null, 0, 0);
      return;
    }
    const { atom, x, y } = this.atomAt(event);
    this.callbacks.onHover(atom, x, y);
  };

  private readonly handlePointerDown = (event: PointerEvent): void => {
    this.pointerDown = event.button === 0 ? { x: event.clientX, y: event.clientY } : null;
    if (this.boxMode && event.button === 0) {
      this.boxFrom = this.local(event);
      this.canvas.setPointerCapture(event.pointerId);
    }
  };

  private readonly handlePointerUp = (event: PointerEvent): void => {
    const down = this.pointerDown;
    this.pointerDown = null;
    const from = this.boxFrom;
    this.boxFrom = null;
    if (from !== null) {
      if (this.canvas.hasPointerCapture(event.pointerId)) this.canvas.releasePointerCapture(event.pointerId);
      this.callbacks.onBoxChange?.(null);
    }
    if (down === null) return;
    if (Math.hypot(event.clientX - down.x, event.clientY - down.y) > CLICK_SLOP) {
      if (from !== null) this.callbacks.onBox?.(this.atomsInBox(from, this.local(event)), keysOf(event));
      return;
    }
    this.callbacks.onPick(this.atomAt(event).atom, keysOf(event));
  };

  private readonly handlePointerLeave = (): void => {
    this.callbacks.onHover(null, 0, 0);
  };
}
