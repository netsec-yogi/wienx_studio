import { Box, Camera, Grid3x3, RotateCcw, Spline } from "lucide-react";
import { useEffect, useMemo, useRef, useState } from "react";
import { Button, IconButton } from "../../components/ui/Button";
import { ErrorBoundary } from "../../components/ui/ErrorBoundary";
import { downloadDataUrl, fileStem } from "../../lib/download";
import { elementColor, sphereRadius } from "../../lib/elementColors";
import { formatFixed } from "../../lib/format";
import { BOND_ATOM_LIMIT, BOND_TOLERANCE, displayBonds, replicateSites, type DisplayAtom } from "../../lib/geometry";
import type { Element, Structure, Vec3 } from "../../types/api";
import { ViewportController, type Box as SelectionBox, type PointerKeys, type Projection, type SceneInput } from "./scene";

interface ViewportProps {
  structure: Structure;
  /** False when the backend reports the lattice itself as invalid. */
  latticeValid: boolean;
  elements: readonly Element[];
  selection: readonly number[];
  /** Sites that are not drawn. */
  hidden: readonly number[];
  /** A drag with the left button draws a selection box instead of turning the view. */
  boxMode: boolean;
  /** A click on an atom (its site) or on empty space (null), with the modifier keys held. */
  onPick: (site: number | null, keys: PointerKeys) => void;
  /** The sites with a drawn atom inside a finished selection box. */
  onBox: (sites: number[], keys: PointerKeys) => void;
}

interface Hover {
  atom: DisplayAtom;
  x: number;
  y: number;
}

interface ThemeColors {
  background: string;
  line: string;
  grid: string;
  selection: string;
}

function readThemeColors(): ThemeColors {
  const style = getComputedStyle(document.documentElement);
  const read = (name: string, fallback: string) => style.getPropertyValue(name).trim() || fallback;
  return {
    background: read("--viewport-bg", "#f7f8fa"),
    line: read("--viewport-line", "#3a4452"),
    grid: read("--viewport-grid", "#aab2bd"),
    selection: read("--focus", "#0b62d6"),
  };
}

/** Colours of the 3D view follow the theme attribute on <html>. */
function useThemeColors(): ThemeColors {
  const [colors, setColors] = useState(readThemeColors);
  useEffect(() => {
    const observer = new MutationObserver(() => setColors(readThemeColors()));
    observer.observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
    return () => observer.disconnect();
  }, []);
  return colors;
}

function triple(values: Vec3, digits: number): string {
  return values.map((value) => formatFixed(value, digits)).join(", ");
}

const REPEAT_OPTIONS = [1, 2, 3] as const;
const AXIS_NAMES = ["a", "b", "c"] as const;

function ViewportCanvas({ structure, latticeValid, elements, selection, hidden, boxMode, onPick, onBox }: ViewportProps) {
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const frameRef = useRef<HTMLDivElement>(null);
  const controllerRef = useRef<ViewportController | null>(null);
  const atomsRef = useRef<readonly DisplayAtom[]>([]);
  const handlersRef = useRef({ onPick, onBox });
  const [box, setBox] = useState<SelectionBox | null>(null);
  const [repeat, setRepeat] = useState<Vec3>([1, 1, 1]);
  const [showBonds, setShowBonds] = useState(false);
  const [projection, setProjection] = useState<Projection>("perspective");
  const [hover, setHover] = useState<Hover | null>(null);
  const colors = useThemeColors();

  const bySymbol = useMemo(() => new Map(elements.map((element) => [element.symbol, element])), [elements]);
  const atoms = useMemo(() => {
    const all = replicateSites(structure.sites, structure.lattice.vectors, repeat);
    if (hidden.length === 0) return all;
    const unseen = new Set(hidden);
    return all.filter((atom) => !unseen.has(atom.site));
  }, [structure, repeat, hidden]);
  const covalent = useMemo(() => structure.sites.map((site) => bySymbol.get(site.element)?.covalent_radius ?? null), [structure, bySymbol]);
  const bonds = useMemo(() => (showBonds ? displayBonds(atoms, covalent) : []), [showBonds, atoms, covalent]);
  const species = useMemo(() => [...new Set(structure.sites.map((site) => site.element))], [structure]);

  const input = useMemo<SceneInput>(
    () => ({
      vectors: structure.lattice.vectors,
      repeat,
      atoms,
      bonds,
      radii: covalent.map(sphereRadius),
      colors: structure.sites.map((site) => elementColor(site.element)),
      selection: new Set(selection),
      lineColor: colors.line,
      gridColor: colors.grid,
      selectionColor: colors.selection,
    }),
    [structure, repeat, atoms, bonds, covalent, selection, colors],
  );

  useEffect(() => {
    atomsRef.current = atoms;
    handlersRef.current = { onPick, onBox };
  }, [atoms, onPick, onBox]);

  useEffect(() => {
    const canvas = canvasRef.current;
    const frame = frameRef.current;
    if (canvas === null || frame === null) return;
    // Throws when WebGL cannot be started; the boundary around this component reports it.
    const controller = new ViewportController(canvas, {
      onHover: (index, x, y) => {
        const atom = index === null ? undefined : atomsRef.current[index];
        setHover(atom === undefined ? null : { atom, x, y });
      },
      onPick: (index, keys) => {
        const atom = index === null ? undefined : atomsRef.current[index];
        handlersRef.current.onPick(atom === undefined ? null : atom.site, keys);
      },
      onBoxChange: setBox,
      onBox: (indices, keys) => {
        const sites = new Set<number>();
        for (const index of indices) {
          const atom = atomsRef.current[index];
          if (atom !== undefined) sites.add(atom.site);
        }
        handlersRef.current.onBox([...sites].sort((a, b) => a - b), keys);
      },
    });
    controllerRef.current = controller;
    const observer = new ResizeObserver(() => controller.resize(frame.clientWidth, frame.clientHeight));
    observer.observe(frame);
    controller.resize(frame.clientWidth, frame.clientHeight);
    return () => {
      observer.disconnect();
      controller.dispose();
      controllerRef.current = null;
    };
  }, []);

  useEffect(() => {
    controllerRef.current?.setBackground(colors.background);
  }, [colors.background]);

  useEffect(() => {
    controllerRef.current?.setInput(input);
  }, [input]);

  useEffect(() => {
    controllerRef.current?.setProjection(projection);
  }, [projection]);

  useEffect(() => {
    controllerRef.current?.setBoxMode(boxMode);
  }, [boxMode, projection]);

  const hoveredSite = hover === null ? undefined : structure.sites[hover.atom.site];
  const bondsSkipped = showBonds && atoms.length > BOND_ATOM_LIMIT;

  return (
    <div className="viewport">
      <div className="viewport__toolbar" role="toolbar" aria-label="3D view">
        <IconButton label="Reset camera" onClick={() => controllerRef.current?.resetCamera()}>
          <RotateCcw size={15} aria-hidden />
        </IconButton>
        <IconButton
          label={projection === "perspective" ? "Projection: perspective. Switch to orthographic" : "Projection: orthographic. Switch to perspective"}
          onClick={() => setProjection(projection === "perspective" ? "orthographic" : "perspective")}
        >
          {projection === "perspective" ? <Box size={15} aria-hidden /> : <Grid3x3 size={15} aria-hidden />}
        </IconButton>
        <span className="viewport__text">{projection === "perspective" ? "Perspective" : "Orthographic"}</span>
        <span className="viewport__sep" />
        <IconButton label="Show bonds (display only)" pressed={showBonds} onClick={() => setShowBonds(!showBonds)}>
          <Spline size={15} aria-hidden />
        </IconButton>
        <span className="viewport__text">Bonds {showBonds ? "on" : "off"}</span>
        <span className="viewport__sep" />
        <span className="viewport__text">
          Cells
        </span>
        {AXIS_NAMES.map((axis, index) => (
          <label key={axis} className="viewport__repeat">
            <span>{axis}</span>
            <select
              aria-label={`Cells drawn along ${axis}`}
              value={repeat[index]}
              onChange={(event) => {
                const next: Vec3 = [...repeat];
                next[index] = Number(event.target.value);
                setRepeat(next);
              }}
            >
              {REPEAT_OPTIONS.map((count) => (
                <option key={count} value={count}>
                  {count}
                </option>
              ))}
            </select>
          </label>
        ))}
        <span className="viewport__spacer" />
        <IconButton
          label="Save the view as a PNG image"
          onClick={() => {
            const image = controllerRef.current?.screenshot();
            if (image !== undefined) downloadDataUrl(`${fileStem(structure.name, "structure")}.png`, image);
          }}
        >
          <Camera size={15} aria-hidden />
        </IconButton>
      </div>

      <div className="viewport__frame" ref={frameRef}>
        <canvas
          ref={canvasRef}
          tabIndex={0}
          aria-label={`3D view of ${structure.name}: ${structure.sites.length} sites, ${atoms.length} atoms drawn. Drag to rotate, right-drag or arrow keys to pan, wheel to zoom. Sites can also be selected in the list on the left.`}
          style={boxMode ? { cursor: "crosshair" } : undefined}
        />
        {box !== null && (
          <div
            className="viewport__box"
            aria-hidden
            style={{
              left: Math.min(box.from.x, box.to.x),
              top: Math.min(box.from.y, box.to.y),
              width: Math.abs(box.to.x - box.from.x),
              height: Math.abs(box.to.y - box.from.y),
            }}
          />
        )}
        {hidden.length > 0 && (
          <div className="viewport__banner" role="status" style={{ top: "auto", bottom: 8 }}>
            {hidden.length} of {structure.sites.length} atoms are hidden in this view; they are still part of the structure.
          </div>
        )}
        {!latticeValid && (
          <div className="viewport__banner" role="status">
            The lattice is reported as invalid; the drawing may be meaningless until it is corrected.
          </div>
        )}
        {hover !== null && hoveredSite !== undefined && (
          <div className="viewport__tooltip" style={{ left: hover.x + 14, top: hover.y + 14 }} role="tooltip">
            <strong>
              {hoveredSite.label || hoveredSite.element} <span className="muted">({hoveredSite.element}, site {hover.atom.site + 1})</span>
            </strong>
            <span className="num">fractional {triple(hover.atom.fractional, 5)}</span>
            <span className="num">Cartesian {triple(hover.atom.position, 4)} Å</span>
          </div>
        )}
        <ul className="viewport__legend" aria-label="Element colours">
          {species.map((symbol) => (
            <li key={symbol}>
              <span className="swatch" style={{ background: elementColor(symbol) }} aria-hidden />
              {symbol}
            </li>
          ))}
        </ul>
      </div>

      {showBonds && (
        <p className="viewport__note">
          <strong>Bonds are display only.</strong> A stick is drawn where two drawn atoms are closer than {BOND_TOLERANCE} × the sum of
          their covalent radii. This is a drawing heuristic, not a statement about bonding
          {bondsSkipped ? `. With more than ${BOND_ATOM_LIMIT} atoms drawn, bonds are not drawn.` : "."}
        </p>
      )}
    </div>
  );
}

/** The 3D view, replaced by an explanation when WebGL cannot be started on this machine. */
export function Viewport(props: ViewportProps) {
  return (
    <ErrorBoundary
      fallback={(error, retry) => (
        <div className="viewport">
          <div className="viewport__frame">
            <div className="viewport__message" role="alert">
              <strong>The 3D view is not available.</strong>
              <span>
                The view could not be started ({error.message}). The structure can still be edited with the panels on both
                sides.
              </span>
              <span>
                <Button onClick={retry}>Try again</Button>
              </span>
            </div>
          </div>
        </div>
      )}
    >
      <ViewportCanvas {...props} />
    </ErrorBoundary>
  );
}
