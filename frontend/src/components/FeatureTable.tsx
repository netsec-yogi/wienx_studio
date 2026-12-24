import type { Feature } from "../types/api";
import { FeatureStatusBadge } from "./ui/Status";

const INTERFACE_LABEL: Record<Feature["interface"], string> = {
  gui: "This application",
  cli: "Command line only",
  none: "Not accessible yet",
};

/** Rows of the backend's feature matrix with their real status. */
export function FeatureTable({ features, caption, showArea = false }: { features: readonly Feature[]; caption: string; showArea?: boolean }) {
  return (
    <div className="table-wrap">
      <table className="table">
        <caption className="sr-only">{caption}</caption>
        <thead>
          <tr>
            <th scope="col">Feature</th>
            {showArea && <th scope="col">Area</th>}
            <th scope="col">Status</th>
            <th scope="col">Available through</th>
            <th scope="col">Note</th>
          </tr>
        </thead>
        <tbody>
          {features.map((feature) => (
            <tr key={feature.id}>
              <th scope="row">{feature.name}</th>
              {showArea && <td>{feature.area}</td>}
              <td>
                <FeatureStatusBadge status={feature.status} />
              </td>
              <td>{INTERFACE_LABEL[feature.interface]}</td>
              <td className="muted">{feature.note}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

/** Features grouped by area, areas in order of first appearance. */
export function groupByArea(features: readonly Feature[]): { area: string; features: Feature[] }[] {
  const groups = new Map<string, Feature[]>();
  for (const feature of features) {
    const group = groups.get(feature.area);
    if (group === undefined) groups.set(feature.area, [feature]);
    else group.push(feature);
  }
  return [...groups.entries()].map(([area, list]) => ({ area, features: list }));
}
