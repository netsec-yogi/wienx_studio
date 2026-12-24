import { ScanSearch } from "lucide-react";
import { Button } from "../../components/ui/Button";
import { Facts, Fold } from "../../components/ui/Panel";
import { useApp, useStructureSession } from "../../state/contexts";

export function SymmetryPanel() {
  const { settings } = useApp();
  const session = useStructureSession();
  const current = session.current;
  if (current === null) return null;

  const result = session.symmetry !== null && session.symmetry.structure === current.structure ? session.symmetry.report : null;
  const stale = session.symmetry !== null && result === null;
  const tolerance = settings?.symmetry_tolerance;

  return (
    <Fold title="Symmetry">
      <div className="stack side-pad">
        <Button
          icon={<ScanSearch size={15} aria-hidden />}
          busy={session.symmetryBusy}
          onClick={() => void session.analyseSymmetry(tolerance)}
        >
          Analyse symmetry
        </Button>
        <p className="muted">
          {tolerance === undefined
            ? "The backend's default tolerance is used."
            : `Tolerance from Settings: ${tolerance} Å.`}
        </p>
        {stale && <p role="status">The structure changed since the last analysis. Analyse again to see its symmetry.</p>}
        {result !== null && (
          <>
            <p>
              <strong>Detected automatically</strong> from the atomic positions with a tolerance of{" "}
              <span className="num">{result.tolerance} Å</span>. Nothing here was specified by you.
            </p>
            <Facts
              items={[
                { label: "Symmetry operations", value: result.operation_count },
                { label: "Point-group order", value: result.point_group_order },
                {
                  label: "Lattice translations in the cell",
                  value: `${result.translation_count}${result.translation_count === 1 ? " (primitive)" : " (not primitive)"}`,
                },
                { label: "Inversion centre", value: result.centrosymmetric ? "yes (centrosymmetric)" : "no" },
              ]}
            />
            <h3>Equivalent sites ({result.orbits.length} orbit{result.orbits.length === 1 ? "" : "s"})</h3>
            <ul className="tree">
              {result.orbits.map((orbit) => (
                <li key={orbit.join(",")}>
                  <button type="button" className="tree__site" onClick={() => session.select(orbit)}>
                    <span>{current.structure.sites[orbit[0] ?? -1]?.element ?? "?"}</span>
                    <span className="num">sites {orbit.map((site) => site + 1).join(", ")}</span>
                  </button>
                </li>
              ))}
            </ul>
            <details className="inline-details">
              <summary>Operations ({result.operations.length})</summary>
              <ol className="operations mono">
                {result.operations.map((operation) => (
                  <li key={operation.xyz}>{operation.xyz}</li>
                ))}
              </ol>
            </details>
            {result.notes.length > 0 && (
              <>
                <h3>Notes</h3>
                <ul className="plain-list">
                  {result.notes.map((note) => (
                    <li key={note}>{note}</li>
                  ))}
                </ul>
              </>
            )}
          </>
        )}
      </div>
    </Fold>
  );
}
