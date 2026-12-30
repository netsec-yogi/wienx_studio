import { ChevronRight } from "lucide-react";
import { useId, useState, type Dispatch, type SetStateAction } from "react";
import { Button } from "../../components/ui/Button";
import { TextField } from "../../components/ui/Field";
import { atomsKey, checkKey, factorError, radiusError, rowStatus, rowsOf, spheresSettings, type RowStatus, type SpheresChoice } from "../../lib/spheres";
import { ApiError, api } from "../../services/api";
import type { CalculationSettings, NewCalculation, SphereAtom, SpheresRecord } from "../../types/api";

interface Props {
  choice: SpheresChoice;
  onChange: Dispatch<SetStateAction<SpheresChoice>>;
  /** What the atoms and their automatic radii depend on: project, struct file, symmetry, how the radii are set. */
  structureKey: string;
  /** The request for the engine with these settings of the spheres, or null while no structure is chosen. */
  request: (settings: Pick<CalculationSettings, "radii" | "nn_factor">) => NewCalculation | null;
  precision: number;
  /** Why the calculation cannot start yet because of this section; shown once a start was tried. */
  error: string | null;
}

const STATUS: Record<RowStatus, { label: string; tone: string }> = {
  valid: { label: "Valid", tone: "success" },
  warning: { label: "Warning", tone: "warning" },
  invalid: { label: "Invalid", tone: "error" },
  unchecked: { label: "Not checked", tone: "neutral" },
};

const bohr = (value: number) => value.toFixed(4);

/**
 * Sphere radii by hand and the check of the spheres by nn, for a new calculation. Two separate things: nn lists the
 * neighbours and finds overlapping spheres and sets no radius; the radii are those of the struct file, of setrmt, or
 * the ones typed here. All numbers shown are the engine's.
 */
export function SpheresSection({ choice, onChange, structureKey, request, precision, error }: Props) {
  const id = useId();
  const [listing, setListing] = useState(false);
  const [checking, setChecking] = useState(false);
  const [output, setOutput] = useState(false);
  const set = (part: Partial<SpheresChoice>) => {
    onChange((before) => ({ ...before, ...part }));
  };
  const message = (problem: unknown, fallback: string) => (problem instanceof ApiError ? problem.message : fallback);

  const listed = choice.listed?.key === structureKey ? choice.listed : null;
  const atoms = listed?.result?.atoms ?? null;
  const key = checkKey(structureKey, choice);
  const check = choice.check?.key === key ? choice.check : null;
  const checkedAtoms = new Map<number, SphereAtom>((check?.result?.atoms ?? []).map((atom) => [atom.atom, atom]));
  const rowsValid = !choice.manual || (atoms !== null && choice.rowsFor === atomsKey(atoms) && atoms.every((atom) => radiusError(choice.rows[atom.atom] ?? "", precision) === null));
  const factorWrong = choice.nn ? factorError(choice.factor) : null;
  const ready = request({}) !== null;

  /** The atoms of the structure with the radii a calculation would take without any typed here. */
  const list = async () => {
    const body = request({});
    if (body === null) return;
    setListing(true);
    try {
      const result = await api.spheres(body);
      onChange((before) => {
        const same = before.rowsFor === atomsKey(result.atoms);
        const start = rowsOf(result.atoms, "rmt");
        // radii typed for these very atoms stay; for other atoms they cannot be kept, and that is said
        const edited = before.rowsFor !== null && !same && Object.keys(before.rows).length > 0;
        return { ...before, listed: { key: structureKey, result, error: null }, rows: same ? before.rows : start, rowsFor: atomsKey(result.atoms), dropped: same ? before.dropped : edited };
      });
    } catch (problem) {
      onChange((before) => ({ ...before, listed: { key: structureKey, result: null, error: message(problem, "The atoms could not be listed.") } }));
    } finally {
      setListing(false);
    }
  };

  const run = async () => {
    const body = request(spheresSettings(choice));
    if (body === null) return;
    setChecking(true);
    try {
      const result = await api.spheres(body);
      onChange((before) => ({ ...before, check: { key, result, error: null } }));
    } catch (problem) {
      onChange((before) => ({ ...before, check: { key, result: null, error: message(problem, "nn could not be run.") } }));
    } finally {
      setChecking(false);
    }
  };

  const type = (atom: SphereAtom, text: string) => {
    onChange((before) => {
      const rows = { ...before.rows, [atom.atom]: text };
      if (before.same) for (const other of atoms ?? []) if (other.element === atom.element) rows[other.atom] = text;
      return { ...before, rows, dropped: false };
    });
  };

  const stale = (choice.manual || choice.nn) && ready && listed === null && !listing;
  const overlaps = check?.result?.overlaps ?? [];
  return (
    <details className="fold spheres" open={choice.manual || choice.nn ? true : undefined}>
      <summary>
        <ChevronRight size={14} className="fold__chevron" aria-hidden />
        <span className="fold__title">RMT / X nn Parameters</span>
        <span className="fold__meta">{choice.manual ? "radii by hand" : "radii as set below"}{choice.nn ? `, nn with factor ${choice.factor.trim()}` : ""}</span>
      </summary>
      <div className="stack spheres__body">
        <p className="muted">
          Two separate steps before the symmetry is set up. The sphere radii (RMT) are those of the struct file or of setrmt, as chosen under “Sphere radii”, unless they are given here by
          hand. X nn lists the neighbours of every atom and finds spheres that overlap: it checks the radii and sets none. Nothing typed here is changed for you: spheres that overlap
          are refused, not shrunk.
        </p>
        <label className="check">
          <input
            type="checkbox"
            checked={choice.manual}
            onChange={(event) => {
              set({ manual: event.target.checked });
              if (event.target.checked && listed === null) void list();
            }}
          />
          Enable manual RMT configuration
        </label>
        <label className="check">
          <input
            type="checkbox"
            checked={choice.nn}
            onChange={(event) => {
              set({ nn: event.target.checked });
              if (event.target.checked && listed === null) void list();
            }}
          />
          Enable X nn
        </label>
        {!ready && (choice.manual || choice.nn) && <p className="muted">Choose the structure first: a project with a structure, or a struct file.</p>}
        {listing && <p role="status">Reading the atoms of the structure…</p>}
        {stale && (
          <div className="row">
            <Button onClick={() => void list()}>Read the atoms of the structure</Button>
            <span className="muted">{choice.listed === null ? "" : "The structure, its symmetry or the way its radii are set was changed."}</span>
          </div>
        )}
        {listed?.error != null && (
          <p className="field__error" role="alert">
            {listed.error}
          </p>
        )}
        {choice.dropped && atoms !== null && (
          <p className="notice notice--warning" role="alert">
            The atoms of the structure are other ones than those the radii were typed for (another structure or another choice of symmetry): the radii below are the automatic ones again.
          </p>
        )}
        {atoms !== null && (choice.manual || choice.nn) && (
          <>
            {listed?.result?.regrouped === true && (
              <p className="notice notice--info">nn found atoms listed as equivalent that are not, and grouped them anew, as the initialisation does: the numbers below are those after that.</p>
            )}
            <div className="table-wrap">
              <table className="table table--dense" aria-label="Sphere radii">
                <thead>
                  <tr>
                    <th scope="col">Atom / site</th>
                    <th scope="col" className="table__num">
                      Atomic number
                    </th>
                    <th scope="col" className="table__num">
                      RMT
                    </th>
                    <th scope="col">Unit</th>
                    <th scope="col" className="table__num">
                      Default RMT (setrmt)
                    </th>
                    <th scope="col">Status</th>
                  </tr>
                </thead>
                <tbody>
                  {atoms.map((atom) => {
                    const text = choice.manual ? (choice.rows[atom.atom] ?? "") : String(atom.rmt);
                    const row = rowStatus(atom, text, precision, checkedAtoms.get(atom.atom));
                    const tone = STATUS[row.status];
                    return (
                      <tr key={atom.atom}>
                        <th scope="row">
                          {atom.atom}: {atom.name}
                          <span className="table__sub">
                            {" "}
                            {atom.element}, {atom.multiplicity} in the cell
                          </span>
                        </th>
                        <td className="table__num num">{atom.atomic_number}</td>
                        <td className="table__num">
                          {choice.manual ? (
                            <input
                              className="input input--numeric spheres__radius"
                              aria-label={`RMT of atom ${atom.atom} (${atom.name})`}
                              aria-invalid={row.status === "invalid" ? true : undefined}
                              aria-describedby={`${id}-status-${atom.atom}`}
                              inputMode="decimal"
                              spellCheck={false}
                              autoComplete="off"
                              value={text}
                              onChange={(event) => {
                                type(atom, event.target.value);
                              }}
                            />
                          ) : (
                            <span className="num">{atom.rmt.toFixed(2)}</span>
                          )}
                        </td>
                        <td>bohr (a.u.)</td>
                        <td className="table__num num">
                          {atom.estimate === null ? "–" : atom.estimate.toFixed(2)}
                          {listed?.result?.radii_from === "file" && atom.estimate !== null && Math.abs(atom.estimate - atom.rmt) > 5e-5 && <span className="table__sub"> (file: {atom.rmt.toFixed(2)})</span>}
                        </td>
                        <td id={`${id}-status-${atom.atom}`}>
                          <span className={`badge badge--${tone.tone}`}>{tone.label}</span>
                          {row.messages.map((text) => (
                            <span key={text} className="table__sub spheres__message">
                              {text}
                            </span>
                          ))}
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
            {choice.manual && (
              <div className="row spheres__actions">
                <label className="check">
                  <input
                    type="checkbox"
                    checked={choice.same}
                    onChange={(event) => {
                      set({ same: event.target.checked });
                    }}
                  />
                  Same radius for all sites of an element
                </label>
                <Button
                  onClick={() => {
                    set({ rows: rowsOf(atoms, "estimate"), dropped: false });
                  }}
                  title="The radii setrmt chooses from the distances to the nearest neighbours"
                >
                  Restore automatic values
                </Button>
              </div>
            )}
            {choice.manual && (
              <p className="muted">
                One row for each inequivalent atom of the struct file the calculation works on{listed?.result?.symmetry_searched === true ? " (after the symmetry search)" : ""}; equivalent
                atoms share their sphere. {RADIUS_HINT} The radii are kept for the whole calculation: every volume of a volume optimization, every geometry of a position optimization
                and the displaced cells of phonons use them unchanged.
              </p>
            )}
          </>
        )}
        {choice.nn && (
          <div className="grid grid--2">
            <TextField
              label="Nearest-neighbour distance factor (f)"
              value={choice.factor}
              onChange={(factor) => {
                set({ factor });
              }}
              error={factorWrong}
              hint="As x nn of WIEN2k asks for it: neighbours are listed up to f times the distance of the nearest one. 2 is the usual answer. The same factor is used by the initialisation."
              numeric
            />
          </div>
        )}
        {(choice.manual || choice.nn) && (
          <div className="row">
            <Button busy={checking} disabled={!ready || !rowsValid || factorWrong !== null} onClick={() => void run()}>
              Run X nn
            </Button>
            <Button
              disabled={check?.result == null}
              aria-expanded={output}
              onClick={() => {
                setOutput(!output);
              }}
            >
              {output ? "Hide X nn output" : "View X nn output"}
            </Button>
            <span role="status">
              {check?.result != null &&
                (check.result.valid
                  ? `No spheres overlap (${check.result.command}).`
                  : `${overlaps.length} pair${overlaps.length === 1 ? "" : "s"} of spheres overlap${overlaps.length === 1 ? "s" : ""}.`)}
              {choice.check !== null && check === null && !checking && "The radii, the factor or the structure changed since nn was run."}
            </span>
          </div>
        )}
        {check?.error != null && (
          <p className="field__error" role="alert">
            {check.error}
          </p>
        )}
        {check?.result != null && (
          <>
            {overlaps.map((pair) => (
              <p key={pair.atoms.join("-")} className="notice notice--warning" role="alert">
                The spheres of atom {pair.atoms[0]} ({pair.names[0]}) and atom {pair.atoms[1]} ({pair.names[1]}) overlap by {bohr(pair.by)} bohr: their distance is {bohr(pair.distance)}{" "}
                bohr, their radii together {bohr(pair.sum_of_radii)}. The calculation would end in its initialisation; give smaller radii.
              </p>
            ))}
            {check.result.warnings.map((text) => (
              <p key={text} className="notice notice--warning">
                {text}
              </p>
            ))}
            <NeighbourTable found={check.result} />
            {output && (
              <pre className="output spheres__output" tabIndex={0} aria-label="Output of X nn">
                {check.result.output}
              </pre>
            )}
            <div className="row">
              <Button
                variant={choice.accepted === key ? "secondary" : "primary"}
                disabled={!check.result.valid || choice.accepted === key}
                onClick={() => {
                  set({ accepted: key });
                }}
              >
                Accept RMT settings and continue
              </Button>
              <span role="status">{choice.accepted === key ? "Accepted: the calculation starts with these radii; the symmetry is set up for them." : ""}</span>
            </div>
          </>
        )}
        {error !== null && (
          <p className="field__error" role="alert">
            {error}
          </p>
        )}
      </div>
    </details>
  );
}

const RADIUS_HINT = "Radii from 0.3 to 5 bohr; spheres may touch but not overlap, and the smallest sphere decides how many plane waves RKmax stands for.";

/** What nn found for every inequivalent atom: its sphere, its nearest neighbour and the neighbours up to the factor. Numbers of the engine. */
export function NeighbourTable({ found }: { found: SpheresRecord }) {
  return (
    <>
      <div className="table-wrap">
        <table className="table table--dense" aria-label="Nearest neighbours">
          <thead>
            <tr>
              <th scope="col">Atom</th>
              <th scope="col" className="table__num">
                RMT (bohr)
              </th>
              <th scope="col">Nearest neighbour</th>
              <th scope="col" className="table__num">
                Distance (bohr)
              </th>
              <th scope="col" className="table__num">
                Sum of radii
              </th>
              <th scope="col" className="table__num">
                Between the spheres
              </th>
              <th scope="col" className="table__num">
                Coordination
              </th>
              <th scope="col">Neighbours up to {found.factor} × nearest</th>
            </tr>
          </thead>
          <tbody>
            {found.atoms.map((atom) => (
              <tr key={atom.atom}>
                <th scope="row">
                  {atom.atom}: {atom.name}
                </th>
                <td className="table__num num">
                  {bohr(atom.rmt)}
                  {atom.by_hand && <span className="table__sub"> by hand</span>}
                </td>
                <td>{atom.nearest === null ? "none" : `${atom.nearest.atom}: ${atom.nearest.name}`}</td>
                <td className="table__num num">{atom.nearest === null ? "–" : bohr(atom.nearest.distance)}</td>
                <td className="table__num num">{atom.nearest === null ? "–" : bohr(atom.nearest.sum_of_radii)}</td>
                <td className="table__num num">{atom.nearest === null ? "–" : atom.nearest.gap < 0 ? `${bohr(atom.nearest.gap)} (overlap)` : bohr(atom.nearest.gap)}</td>
                <td className="table__num num">{atom.coordination}</td>
                <td>{atom.neighbours.map((shell) => `${shell.count} × ${shell.name} at ${shell.distance.toFixed(3)}`).join(", ")}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="muted">
        Coordination: the neighbours no farther than 5 % beyond the nearest one. “Between the spheres” is the distance to the nearest neighbour less the two radii; touching spheres have
        0.
      </p>
    </>
  );
}
