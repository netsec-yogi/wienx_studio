import { CircleOff } from "lucide-react";
import { FeatureTable } from "../components/FeatureTable";
import { PageHeader, Panel } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { useAsyncData } from "../lib/useAsyncData";
import { api } from "../services/api";
import type { Feature } from "../types/api";

export interface PendingPageSpec {
  title: string;
  /** What this workspace is for, once its engine exists. */
  purpose: string;
  /** What exactly is missing today. */
  missing: string;
  /** Words looked for in a feature's id, area and name to decide that it belongs to this page. */
  keywords: readonly string[];
}

export const PENDING_PAGES = {
  calculations: {
    title: "Calculation Studio",
    purpose: "Set up electronic-structure calculations for a project.",
    missing:
      "WienX cannot run an electronic-structure calculation yet: the self-consistent-field engine does not exist. No calculation can be configured or started here, and nothing on this page is a computed result. Entries marked “Command line only” are separate programs that this application does not start.",
    keywords: ["engine", "calc", "scf", "lapw", "numerics"],
  },
  jobs: {
    title: "Job Manager",
    purpose: "Queue, monitor, pause and resume calculations.",
    missing: "There is no job system yet because there is no calculation engine to run. No jobs exist and none are shown.",
    keywords: ["job", "queue", "schedul", "runtime", "checkpoint", "mpi"],
  },
  visualization: {
    title: "Visualization",
    purpose: "Plot band structures, densities of states and charge densities.",
    missing:
      "There are no calculation results to plot yet, so no charts are shown. The crystal structure itself can be viewed in Structure Studio.",
    keywords: ["visual", "plot", "band", "dos", "optic", "isosurface", "charge density"],
  },
  results: {
    title: "Results",
    purpose: "Browse, compare and export the results of finished calculations.",
    missing: "No calculation has ever been run by this application, so there are no results to list.",
    keywords: ["result", "hdf5", "energy", "forces", "efg", "band", "dos", "optic"],
  },
} as const satisfies Record<string, PendingPageSpec>;

function relevant(features: readonly Feature[], keywords: readonly string[]): Feature[] {
  return features.filter((feature) => {
    const text = `${feature.id} ${feature.area} ${feature.name}`.toLowerCase();
    return keywords.some((keyword) => text.includes(keyword));
  });
}

/** Honest page for a workspace whose backend does not exist yet. */
export function EnginePendingPage({ spec }: { spec: PendingPageSpec }) {
  const features = useAsyncData(api.features);
  const matching = features.data === null ? [] : relevant(features.data, spec.keywords);
  const listed = matching.length > 0 ? matching : (features.data ?? []);

  return (
    <div className="page">
      <PageHeader title={spec.title} description={spec.purpose} />
      <div className="notice notice--info" role="note">
        <CircleOff size={18} aria-hidden />
        <div>
          <strong>Not available in this version.</strong> {spec.missing}
        </div>
      </div>
      <Panel title={matching.length > 0 ? "Status of the related features" : "Status of all features"}>
        {features.loading && <LoadingState label="Reading the feature matrix…" />}
        {features.error !== null && <ErrorState title="The feature matrix could not be read" error={features.error} onRetry={features.reload} />}
        {features.data !== null && listed.length === 0 && (
          <EmptyState icon={<CircleOff size={26} aria-hidden />} title="The backend lists no features" />
        )}
        {features.data !== null && listed.length > 0 && (
          <div className="stack">
            <p className="muted">
              {matching.length > 0
                ? "Taken from the backend's feature matrix; entries are picked by matching their names against this workspace."
                : "The backend's feature matrix has no entry that names this workspace, so the complete matrix is shown."}{" "}
              The full matrix is on the Validation page.
            </p>
            <FeatureTable features={listed} caption={`Feature status related to ${spec.title}`} showArea />
          </div>
        )}
      </Panel>
    </div>
  );
}
