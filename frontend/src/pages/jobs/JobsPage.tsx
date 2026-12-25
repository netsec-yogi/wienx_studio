import { Ban, CircleCheck, CircleDashed, CircleX, ListChecks, LoaderCircle, Plus, Trash2, TriangleAlert } from "lucide-react";
import { useState } from "react";
import { Button, IconButton } from "../../components/ui/Button";
import { ConfirmDialog } from "../../components/ui/Dialog";
import { PageHeader, Panel } from "../../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../../components/ui/States";
import { StatusBadge } from "../../components/ui/Status";
import { formatDateTime } from "../../lib/format";
import { JOB_STATES, activity, formatDuration, isFinal } from "../../lib/jobs";
import { navigate, routes } from "../../lib/router";
import { usePolled } from "../../lib/usePolled";
import { api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { JobState, JobSummary } from "../../types/api";
import { NewCalculationDialog } from "./NewCalculationDialog";

const ICONS: Record<JobState, typeof CircleCheck> = {
  queued: CircleDashed,
  running: LoaderCircle,
  completed: CircleCheck,
  failed: CircleX,
  cancelled: Ban,
  interrupted: TriangleAlert,
};

export function JobStateBadge({ state }: { state: JobState }) {
  const Icon = ICONS[state];
  const { tone, label } = JOB_STATES[state];
  return (
    <StatusBadge tone={tone} icon={<Icon size={13} className={state === "running" ? "spin" : undefined} aria-hidden />}>
      {label}
    </StatusBadge>
  );
}

export const anyActive = (jobs: JobSummary[]) => jobs.some((entry) => !isFinal(entry.job.state));

interface JobTableProps {
  jobs: readonly JobSummary[];
  projectName: (id: string) => string;
  /** Without these the table has no column of actions. */
  onCancel?: (job: JobSummary) => void;
  onDelete?: (job: JobSummary) => void;
}

export function JobTable({ jobs, projectName, onCancel, onDelete }: JobTableProps) {
  return (
    <div className="table-wrap">
      <table className="table">
        <caption className="sr-only">Calculations</caption>
        <thead>
          <tr>
            <th scope="col">Name</th>
            <th scope="col">Project</th>
            <th scope="col">Status</th>
            <th scope="col">Stage</th>
            <th scope="col" className="table__num">
              Total energy (Ry)
            </th>
            <th scope="col">Submitted</th>
            <th scope="col" className="table__num">
              Run time
            </th>
            {onCancel !== undefined && onDelete !== undefined && <th scope="col">Actions</th>}
          </tr>
        </thead>
        <tbody>
          {jobs.map((entry) => (
            <tr key={entry.job.id}>
              <th scope="row">
                <button type="button" className="link-btn" onClick={() => navigate(routes.job(entry.job.id))}>
                  {entry.job.name}
                </button>
              </th>
              <td>{projectName(entry.job.project_id)}</td>
              <td>
                <JobStateBadge state={entry.job.state} />
              </td>
              <td>{activity(entry)}</td>
              <td className="table__num num">{entry.energy ?? <span className="muted">–</span>}</td>
              <td className="num">{formatDateTime(entry.job.created_at)}</td>
              <td className="table__num num">{formatDuration(entry.elapsed_seconds)}</td>
              {onCancel !== undefined && onDelete !== undefined && (
                <td>
                  {isFinal(entry.job.state) ? (
                    <IconButton label={`Delete ${entry.job.name}`} onClick={() => onDelete(entry)}>
                      <Trash2 size={15} aria-hidden />
                    </IconButton>
                  ) : (
                    <IconButton label={`Cancel ${entry.job.name}`} onClick={() => onCancel(entry)}>
                      <Ban size={15} aria-hidden />
                    </IconButton>
                  )}
                </td>
              )}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

type Pending = { kind: "cancel" | "delete"; job: JobSummary } | null;

/** Confirms and carries out cancel and delete; used by the list and by the page of one job. */
export function JobActionDialog({ pending, onClose, onDone }: { pending: Pending; onClose: () => void; onDone: (kind: "cancel" | "delete") => void }) {
  const { reportError, notify } = useApp();
  const [busy, setBusy] = useState(false);
  if (pending === null) return null;
  const { kind, job } = pending;
  const run = async () => {
    setBusy(true);
    try {
      if (kind === "cancel") await api.cancelJob(job.job.id);
      else await api.deleteJob(job.job.id);
      notify("success", kind === "cancel" ? `“${job.job.name}” cancelled` : `“${job.job.name}” deleted`);
      onDone(kind);
    } catch (error) {
      reportError(error);
    }
    setBusy(false);
    onClose();
  };
  return (
    <ConfirmDialog
      title={kind === "cancel" ? `Cancel “${job.job.name}”?` : `Delete “${job.job.name}”?`}
      confirmLabel={kind === "cancel" ? "Cancel calculation" : "Delete calculation"}
      danger
      busy={busy}
      onConfirm={() => void run()}
      onCancel={onClose}
    >
      {kind === "cancel" ? (
        <p>The calculation is stopped at once. Its files stay, and it can be continued later from the last iteration that finished.</p>
      ) : (
        <p>The calculation and all its files are removed from the data directory. This cannot be undone.</p>
      )}
    </ConfirmDialog>
  );
}

export function JobsPage() {
  const { projects, currentProjectId } = useApp();
  const jobs = usePolled(api.jobs, anyActive);
  const [creating, setCreating] = useState(false);
  const [pending, setPending] = useState<Pending>(null);
  const available = (projects ?? []).filter((project) => !project.archived);
  const projectName = (id: string) => projects?.find((project) => project.id === id)?.name ?? "(project removed)";
  const create = (
    <Button variant="primary" icon={<Plus size={15} aria-hidden />} onClick={() => setCreating(true)} disabled={available.length === 0}>
      New calculation
    </Button>
  );

  return (
    <div className="page">
      <PageHeader
        title="Job Manager"
        description="Self-consistent calculations run by the WienX engine, one at a time, each in a process and a directory of its own."
        actions={create}
      />
      <Panel title="Calculations">
        {jobs.data === null && jobs.loading && <LoadingState label="Reading the calculations…" />}
        {jobs.error !== null && <ErrorState title="The calculations could not be read" error={jobs.error} onRetry={jobs.reload} />}
        {jobs.data !== null && jobs.data.length === 0 && (
          <EmptyState icon={<ListChecks size={26} aria-hidden />} title="No calculations yet" actions={create}>
            <p>
              {available.length === 0
                ? "A calculation belongs to a project. Create a project first."
                : "Start one from a WIEN2k struct file. The engine covers calculations without spin polarisation; see the Validation page for what has been checked against WIEN2k."}
            </p>
          </EmptyState>
        )}
        {jobs.data !== null && jobs.data.length > 0 && (
          <JobTable
            jobs={jobs.data}
            projectName={projectName}
            onCancel={(job) => setPending({ kind: "cancel", job })}
            onDelete={(job) => setPending({ kind: "delete", job })}
          />
        )}
      </Panel>
      {creating && (
        <NewCalculationDialog
          projects={available}
          projectId={currentProjectId}
          onClose={() => setCreating(false)}
          onSubmitted={(job) => {
            jobs.reload();
            navigate(routes.job(job.job.id));
          }}
        />
      )}
      <JobActionDialog pending={pending} onClose={() => setPending(null)} onDone={jobs.reload} />
    </div>
  );
}
