import { ListChecks } from "lucide-react";
import { useCallback } from "react";
import { Button } from "../../components/ui/Button";
import { EmptyState, ErrorState, LoadingState } from "../../components/ui/States";
import { isFinal } from "../../lib/jobs";
import { navigate, routes } from "../../lib/router";
import { usePolled } from "../../lib/usePolled";
import { api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { JobSummary } from "../../types/api";
import { JobTable, anyActive } from "./JobsPage";

const toJobManager = <Button onClick={() => navigate(routes.jobs)}>Open the Job Manager</Button>;

function Listing({ jobs, empty, emptyText }: { jobs: ReturnType<typeof usePolled<JobSummary[]>>; empty: string; emptyText: string }) {
  const { projects } = useApp();
  if (jobs.data === null) {
    return jobs.error !== null ? (
      <ErrorState title="The calculations could not be read" error={jobs.error} onRetry={jobs.reload} />
    ) : (
      <LoadingState label="Reading the calculations…" />
    );
  }
  if (jobs.data.length === 0) {
    return (
      <EmptyState icon={<ListChecks size={26} aria-hidden />} title={empty} actions={toJobManager}>
        <p>{emptyText}</p>
      </EmptyState>
    );
  }
  return <JobTable jobs={jobs.data} projectName={(id) => projects?.find((project) => project.id === id)?.name ?? "(project removed)"} />;
}

/** Calculations that are queued or running, for the dashboard. */
export function ActiveJobs() {
  const load = useCallback(async () => (await api.jobs()).filter((entry) => !isFinal(entry.job.state)), []);
  const jobs = usePolled(load, anyActive);
  return (
    <Listing
      jobs={jobs}
      empty="No calculation is running"
      emptyText="Calculations are started and followed in the Job Manager. Finished ones are listed there with their results."
    />
  );
}

/** All calculations of one project. */
export function ProjectJobs({ projectId }: { projectId: string }) {
  const load = useCallback(() => api.projectJobs(projectId), [projectId]);
  const jobs = usePolled(load, anyActive);
  return (
    <Listing
      jobs={jobs}
      empty="No calculations for this project"
      emptyText="A self-consistent calculation without spin polarisation can be started in the Job Manager from a WIEN2k struct file."
    />
  );
}
