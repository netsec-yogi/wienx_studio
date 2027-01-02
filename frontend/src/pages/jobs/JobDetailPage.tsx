import { describeRadii, optionOf } from "../../lib/spheres";
import { ArrowLeft, Ban, ChartLine, Check, CircleStop, CopyPlus, Minus, Play, RefreshCw, Trash2 } from "lucide-react";
import { useCallback, useState } from "react";
import { Button } from "../../components/ui/Button";
import { Facts, PageHeader, Panel } from "../../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../../components/ui/States";
import { formatBytes, formatDateTime } from "../../lib/format";
import { activity, describeHubbard, formatDuration, isFinal } from "../../lib/jobs";
import { navigate, routes } from "../../lib/router";
import { useAsyncData } from "../../lib/useAsyncData";
import { usePolled } from "../../lib/usePolled";
import { api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { IterationRecord, JobDetail } from "../../types/api";
import { BandPlot } from "./BandPlot";
import { DosPlot } from "./DosPlot";
import { OpticsPlot } from "./OpticsPlot";
import { EosPanel } from "./EosPlot";
import { ShapePanel } from "./ShapePlot";
import { SurfacePanel } from "./SurfacePlot";
import { EV_ANGSTROM_PER_MRY_BOHR, PositionsPanel } from "./ForcePlot";
import { JobActionDialog, JobStateBadge } from "./JobsPage";
import { PhononPanel } from "./PhononPlot";
import { NewCalculationDialog } from "./NewCalculationDialog";
import { PostProcessDialog } from "./PostProcessDialog";
import { NeighbourTable } from "./SpheresSection";
import type { CalculationTemplate } from "../../lib/template";

const WIDTH = 600;
const HEIGHT = 120;

/**
 * Charge distance of every finished iteration on a logarithmic scale. Only the
 * values the engine recorded are drawn; nothing is interpolated or extrapolated.
 */
function DistanceChart({ records }: { records: readonly IterationRecord[] }) {
  const points = records
    .map((record) => ({ n: record.number, value: Number(record.distance) }))
    .filter((point) => Number.isFinite(point.value) && point.value > 0);
  if (points.length < 2) return null;
  const logs = points.map((point) => Math.log10(point.value));
  const top = Math.ceil(Math.max(...logs));
  const bottom = Math.floor(Math.min(...logs));
  const span = top - bottom || 1;
  const first = points[0]?.n ?? 1;
  const last = points.at(-1)?.n ?? first + 1;
  const x = (n: number) => ((n - first) / (last - first || 1)) * WIDTH;
  const y = (log: number) => ((top - log) / span) * HEIGHT;
  const line = points.map((point, index) => `${index === 0 ? "M" : "L"}${x(point.n).toFixed(1)},${y(Math.log10(point.value)).toFixed(1)}`).join("");
  return (
    <figure className="chart">
      <div className="chart__plot" style={{ height: HEIGHT }}>
        <span className="chart__tick chart__tick--top num">
          10<sup>{top}</sup> e
        </span>
        <span className="chart__tick chart__tick--bottom num">
          10<sup>{bottom}</sup> e
        </span>
        <svg viewBox={`0 0 ${WIDTH} ${HEIGHT}`} preserveAspectRatio="none" role="img" aria-label="Charge distance per iteration, logarithmic scale">
          {[0.25, 0.5, 0.75].map((fraction) => (
            <line key={fraction} className="chart__grid" x1={0} x2={WIDTH} y1={HEIGHT * fraction} y2={HEIGHT * fraction} />
          ))}
          <path d={line} className="chart__line chart__line--primary" />
        </svg>
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          Charge distance of iterations {first} to {last}, logarithmic scale. Only recorded values are drawn.
        </span>
      </figcaption>
    </figure>
  );
}

function Flag({ value }: { value: boolean | null | undefined }) {
  if (value === null || value === undefined) return <span className="muted">not tested</span>;
  return value ? (
    <span>
      <Check size={13} aria-hidden /> yes
    </span>
  ) : (
    <span>
      <Minus size={13} aria-hidden /> no
    </span>
  );
}

function Convergence({ detail }: { detail: JobDetail }) {
  const records = detail.iteration_records;
  if (records.length === 0) {
    return (
      <p className="muted">
        {isFinal(detail.job.state) ? "No iteration was finished." : "No iteration is finished yet. The first one appears here when its five programs have run."}
      </p>
    );
  }
  // only a spin-polarized calculation records a moment
  const magnetic = records.some((record) => record.moment != null);
  // only a series of volumes says which volume an iteration belongs to
  const volumes = records.some((record) => record.volume !== undefined);
  // only an optimization of positions says which geometry, and only a calculation with free coordinates has forces
  const geometries = records.some((record) => record.geometry !== undefined);
  const forces = records.some((record) => record.largest_force !== undefined);
  return (
    <div className="stack">
      <DistanceChart records={records} />
      <div className="table-wrap table-wrap--scroll">
        <table className="table table--dense">
          <caption className="sr-only">SCF iterations</caption>
          <thead>
            <tr>
              <th scope="col" className="table__num">
                Iteration
              </th>
              {volumes && (
                <th scope="col" className="table__num">
                  {detail.job.volume_options?.[0] === "-coa" || detail.job.volume_options?.[0] === "-boa" ? "Ratio" : detail.job.volume_options?.includes("-coa") === true ? "Point" : "Volume"}
                </th>
              )}
              {geometries && (
                <th scope="col" className="table__num">
                  Geometry
                </th>
              )}
              <th scope="col" className="table__num">
                Total energy (Ry)
              </th>
              <th scope="col" className="table__num">
                Charge distance (e)
              </th>
              <th scope="col" className="table__num">
                Fermi energy (Ry)
              </th>
              {magnetic && (
                <th scope="col" className="table__num">
                  Spin moment (μB)
                </th>
              )}
              {forces && (
                <th scope="col" className="table__num">
                  Largest force (eV/Å)
                </th>
              )}
              <th scope="col">Energy converged</th>
              <th scope="col">Charge converged</th>
              {forces && <th scope="col">Forces settled</th>}
              <th scope="col" className="table__num">
                Time
              </th>
            </tr>
          </thead>
          <tbody>
            {records.map((record) => (
              <tr key={record.number}>
                <th scope="row" className="table__num num">
                  {record.number}
                </th>
                {volumes && <td className="table__num num">{record.volume ?? "–"}</td>}
                {geometries && <td className="table__num num">{record.geometry ?? "–"}</td>}
                <td className="table__num num">{record.energy ?? "–"}</td>
                <td className="table__num num">{record.distance ?? "–"}</td>
                <td className="table__num num">{record.fermi_energy ?? "–"}</td>
                {magnetic && <td className="table__num num">{record.moment ?? "–"}</td>}
                {forces && (
                  <td className="table__num num">
                    {record.largest_force === undefined ? "–" : `${(record.largest_force * EV_ANGSTROM_PER_MRY_BOHR).toFixed(4)}${record.total_forces === true ? "" : " (partial)"}`}
                  </td>
                )}
                <td>
                  <Flag value={record.energy_converged} />
                </td>
                <td>
                  <Flag value={record.charge_converged} />
                </td>
                {forces && (
                  <td>
                    <Flag value={record.force_converged} />
                  </td>
                )}
                <td className="table__num num">{record.seconds === undefined ? "–" : `${record.seconds.toFixed(1)} s`}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="muted">Numbers are shown as the engine printed them into case.scf. The count of iterations a cycle needs is not known in advance.</p>
      {forces && (
        <p className="muted">
          Forces: the largest on an atom in this iteration. They are partial (without the valence part, and no measure of the force) until energy and charge have converged and the
          forces of three iterations agree; the iterations after that print total forces.
        </p>
      )}
    </div>
  );
}

function Log({ jobId, live }: { jobId: string; live: boolean }) {
  const load = useCallback(() => api.jobLog(jobId), [jobId]);
  const log = usePolled(load, () => live, 3000);
  if (log.data === null) {
    return log.error !== null ? <ErrorState title="The output could not be read" error={log.error} onRetry={log.reload} /> : <LoadingState label="Reading the output…" />;
  }
  if (log.data.text === "") return <p className="muted">The engine has written nothing yet.</p>;
  return (
    <pre className="output" tabIndex={0} aria-label="Output of the engine">
      {log.data.text}
    </pre>
  );
}

function Files({ jobId, live }: { jobId: string; live: boolean }) {
  const { reportError } = useApp();
  const load = useCallback(() => api.jobFiles(jobId), [jobId]);
  const files = useAsyncData(load);
  const [shown, setShown] = useState<{ name: string; text: string; truncated: boolean } | null>(null);
  const open = async (name: string) => {
    try {
      setShown(await api.jobFile(jobId, name));
    } catch (error) {
      reportError(error);
    }
  };
  if (files.data === null) {
    return files.error !== null ? <ErrorState title="The files could not be listed" error={files.error} onRetry={files.reload} /> : <LoadingState label="Listing the files…" />;
  }
  return (
    <div className="stack">
      <div className="row">
        <span className="muted">
          {files.data.length} files of the calculation, named as WIEN2k names them (case.scf holds the results of every iteration).
        </span>
        {live && (
          <Button icon={<RefreshCw size={14} aria-hidden />} onClick={files.reload}>
            Refresh
          </Button>
        )}
      </div>
      <ul className="file-list">
        {files.data.map((file) => (
          <li key={file.name}>
            <button type="button" className="link-btn mono" onClick={() => void open(file.name)} aria-pressed={shown?.name === file.name}>
              {file.name}
            </button>
            <span className="muted num"> {formatBytes(file.size)}</span>
          </li>
        ))}
      </ul>
      {shown !== null && (
        <div className="stack">
          <h3 className="mono">{shown.name}</h3>
          {shown.truncated && <p className="muted">Only the end of the file is shown (256 KiB).</p>}
          <pre className="output" tabIndex={0} aria-label={`Content of ${shown.name}`}>
            {shown.text}
          </pre>
        </div>
      )}
    </div>
  );
}

type Tab = "eos" | "positions" | "phonons" | "convergence" | "bands" | "dos" | "optics" | "output" | "files";
const TABS: readonly { id: Tab; label: string }[] = [
  { id: "eos", label: "Equation of state" },
  { id: "positions", label: "Position optimization" },
  { id: "phonons", label: "Phonons" },
  { id: "convergence", label: "Convergence" },
  { id: "bands", label: "Band structure" },
  { id: "dos", label: "Densities of states" },
  { id: "optics", label: "Optical spectra" },
  { id: "output", label: "Output" },
  { id: "files", label: "Files" },
];

export function JobDetailPage({ jobId }: { jobId: string }) {
  const { projects, reportError, notify } = useApp();
  const load = useCallback(() => api.job(jobId), [jobId]);
  const detail = usePolled(load, (data) => !isFinal(data.job.state));
  const [tab, setTab] = useState<Tab | null>(null);
  const [pending, setPending] = useState<{ kind: "cancel" | "delete"; job: JobDetail } | null>(null);
  const [continuing, setContinuing] = useState(false);
  const [asking, setAsking] = useState(false);
  const [alike, setAlike] = useState<CalculationTemplate | null>(null);
  const [preparing, setPreparing] = useState(false);
  const reload = detail.reload;
  /** Opens the dialog for a new calculation with the settings of this one and, if it started from a struct file, that file. */
  const again = async (from: JobDetail) => {
    const settings = from.job.settings;
    if (settings == null) return;
    setPreparing(true);
    try {
      let file: CalculationTemplate["file"] = null;
      if (!from.job.from_structure) {
        // the file as it was given: the engine keeps it beside the one its initialisation works on
        const names = (await api.jobFiles(jobId)).map((entry) => entry.name);
        const given = await api.jobFile(jobId, names.includes("case.struct_given") ? "case.struct_given" : "case.struct");
        if (given.truncated) {
          notify("error", "The struct file of this calculation is too large to be read back", "Start a new calculation and choose the file again.");
          return;
        }
        file = { name: `${from.job.name}.struct`, size: given.size, text: given.text };
      }
      setAlike({ name: from.job.name, projectId: from.job.project_id, fromStructure: from.job.from_structure, file, settings });
    } catch (error) {
      reportError(error);
    } finally {
      setPreparing(false);
    }
  };
  const stop = async () => {
    try {
      const asked = await api.stopJob(jobId);
      notify("success", asked.job.state === "running" ? `“${asked.job.name}” stops after the iteration that is running` : `“${asked.job.name}” left the queue`);
      reload();
    } catch (error) {
      reportError(error);
    }
  };
  const goOn = async () => {
    setContinuing(true);
    try {
      const continued = await api.continueJob(jobId);
      notify("success", `“${continued.job.name}” continues`);
      reload();
    } catch (error) {
      reportError(error);
    }
    setContinuing(false);
  };
  const back = (
    <Button icon={<ArrowLeft size={15} aria-hidden />} onClick={() => navigate(routes.jobs)}>
      All calculations
    </Button>
  );

  if (detail.data === null) {
    return (
      <div className="page">
        {detail.error !== null ? (
          <EmptyState icon={null} title="This calculation cannot be shown" actions={back}>
            <ErrorState title="The calculation could not be read" error={detail.error} onRetry={detail.reload} />
          </EmptyState>
        ) : (
          <LoadingState label="Reading the calculation…" />
        )}
      </div>
    );
  }

  const data = detail.data;
  const { job, end } = data;
  const live = !isFinal(job.state);
  const project = projects?.find((entry) => entry.id === job.project_id);
  const options = [...job.init_options, ...job.scf_options].join(" ");
  // what the calculation has, or is making now because it was asked for afterwards
  const bandsOptions = job.post?.bands_options ?? job.bands_options ?? null;
  const dosOptions = job.post?.dos_options ?? job.dos_options ?? null;
  const opticsOptions = job.post?.optics_options ?? job.optics_options ?? null;
  // a series of volumes opens on its equation of state
  const series = job.volume_options != null;
  // the series is one of ratios c/a at constant volume
  const shaped = job.volume_options?.[0] === "-coa" || job.volume_options?.[0] === "-boa";
  // every volume at every ratio
  const gridded = job.volume_options?.[0] === "-volumes" && job.volume_options.includes("-coa");
  const relaxed = job.position_options != null;
  const phonons = job.phonon_options != null;
  const shownTab: Tab = tab ?? (series ? "eos" : relaxed ? "positions" : phonons ? "phonons" : "convergence");
  const usage = job.usage;
  const busy = usage !== null && data.elapsed_seconds !== null && data.elapsed_seconds >= 1 ? usage.cpu_seconds / data.elapsed_seconds : null;
  return (
    <div className="page">
      <PageHeader
        title={job.name}
        description={
          <span className="row">
            <JobStateBadge state={job.state} /> <span>{activity(data)}</span>
          </span>
        }
        actions={
          <div className="row">
            {back}
            {data.can_continue && (
              <Button variant="primary" icon={<Play size={15} aria-hidden />} onClick={() => void goOn()} disabled={continuing}>
                Continue
              </Button>
            )}
            {job.settings != null && (
              <Button
                icon={<CopyPlus size={15} aria-hidden />}
                onClick={() => void again(data)}
                busy={preparing}
                title="Opens the dialog for a new calculation filled with the settings of this one, and with its struct file if it started from one"
              >
                New calculation with these settings
              </Button>
            )}
            {data.can_post_process && (
              <Button icon={<ChartLine size={15} aria-hidden />} onClick={() => setAsking(true)}>
                Bands, densities of states, optical spectra
              </Button>
            )}
            {live && !data.post_processing && (
              <Button
                icon={<CircleStop size={15} aria-hidden />}
                onClick={() => void stop()}
                disabled={job.stop_requested}
                title="The engine finishes the iteration it is in and ends; the calculation can be continued without losing anything"
              >
                {job.stop_requested ? "Stopping…" : "Stop after this iteration"}
              </Button>
            )}
            {live ? (
              <Button variant="danger" icon={<Ban size={15} aria-hidden />} onClick={() => setPending({ kind: "cancel", job: data })}>
                Cancel
              </Button>
            ) : (
              <Button variant="danger" icon={<Trash2 size={15} aria-hidden />} onClick={() => setPending({ kind: "delete", job: data })}>
                Delete
              </Button>
            )}
          </div>
        }
      />
      {job.state === "failed" && (
        <div className="notice notice--warning" role="alert">
          <div>
            <strong>The engine stopped.</strong> {job.message} The Output tab has everything it wrote.
          </div>
        </div>
      )}
      {job.state === "completed" && job.message !== "" && (
        <div className="notice notice--warning" role="alert">
          <div>
            <strong>The calculation itself is as it was.</strong> What was asked for afterwards is missing: {job.message}. The Output tab has everything the engine wrote.
          </div>
        </div>
      )}
      <div className="grid grid--2">
        <Panel title="Calculation">
          <Facts
            items={[
              {
                label: "Project",
                value:
                  project === undefined ? (
                    "(project removed)"
                  ) : (
                    <button type="button" className="link-btn" onClick={() => navigate(routes.project(project.id))}>
                      {project.name}
                    </button>
                  ),
              },
              { label: "Submitted", value: formatDateTime(job.created_at) },
              { label: "Started", value: job.started_at === null ? "–" : formatDateTime(job.started_at) },
              { label: job.continued > 0 ? "Run time, all runs" : "Run time", value: formatDuration(data.elapsed_seconds) },
              ...(job.continued > 0 ? [{ label: "Continued", value: job.continued === 1 ? "once" : `${job.continued} times` }] : []),
              ...(job.displaced > 0
                ? [{ label: "Put back for memory", value: `${job.displaced === 1 ? "once" : `${job.displaced} times`}: ended because the memory did not suffice, and continued later` }]
                : []),
              { label: "Engine options", value: options === "" ? "defaults" : <code>{options}</code> },
              ...(bandsOptions === null ? [] : [{ label: "Band structure", value: bandsOptions.length === 0 ? "on the usual path of the lattice" : <code>{bandsOptions.join(" ")}</code> }]),
              ...(dosOptions === null ? [] : [{ label: "Densities of states", value: dosOptions.length === 0 ? "from the k-mesh of the cycle" : <code>{dosOptions.join(" ")}</code> }]),
              ...(opticsOptions === null ? [] : [{ label: "Optical spectra", value: <code>{opticsOptions.join(" ")}</code> }]),
              ...((job.post_runs ?? 0) > 0 ? [{ label: "Asked for afterwards", value: job.post_runs === 1 ? "once" : `${job.post_runs ?? 0} times` }] : []),
              { label: "Structure", value: job.from_structure ? "of the project, written atom by atom" : "struct file" },
              {
                label: "Symmetry",
                value: !job.find_symmetry
                  ? "as the structure gives it"
                  : job.symmetry_tolerance === null
                    ? "space group and equivalent atoms found first (sgroup)"
                    : `found with tolerance ${job.symmetry_tolerance}, atoms moved onto their sites, then sgroup`,
              },
              ...(job.spin_operation === undefined || job.spin_operation === null
                ? []
                : [{ label: "Antiferromagnet", value: job.spin_operation === "auto" ? "spin down from spin up by an operation that the engine finds" : <>spin down from spin up by the operation <code>{job.spin_operation}</code></> }]),
              ...(job.hubbard_options == null ? [] : [{ label: "Hubbard U", value: describeHubbard(job.hubbard_options) ?? <code>{job.hubbard_options.join(" ")}</code> }]),
              ...(job.phonon_options == null ? [] : [{ label: "Phonons", value: <code>{job.phonon_options.join(" ")}</code> }]),
              { label: "Sphere radii", value: job.set_radii ? "set from the neighbour distances (setrmt)" : "as in the struct file" },
              ...(describeRadii(job.init_options) === null ? [] : [{ label: "Radii by hand", value: describeRadii(job.init_options) }]),
              ...(optionOf(job.init_options, "-nn") === null ? [] : [{ label: "X nn", value: `spheres checked before the symmetry was set up, neighbours up to ${optionOf(job.init_options, "-nn")} × the nearest distance` }]),
              { label: "Threads", value: job.threads === null ? "chosen by the engine (all cores)" : String(job.threads) },
              {
                label: "Processor time",
                value:
                  usage === null
                    ? "not measured"
                    : `${formatDuration(usage.cpu_seconds)}${busy === null ? "" : ` (${busy.toFixed(busy < 10 ? 2 : 1)} cores busy on average)`}`,
              },
              {
                label: "Memory",
                value:
                  usage === null
                    ? "not measured"
                    : `${usage.memory_bytes === null ? "" : `${formatBytes(usage.memory_bytes)} now, `}largest ${formatBytes(usage.peak_memory_bytes)}`,
              },
              {
                label: "Memory expected",
                value: data.estimated_memory_bytes === null ? "not estimated yet (after the initialisation)" : `${formatBytes(data.estimated_memory_bytes)}, estimated by the engine before the cycle`,
              },
              { label: "Identifier", value: <code>{job.id}</code> },
            ]}
          />
        </Panel>
        <Panel title="Result">
          {end === null || end.result === "failed" ? (
            <p className="muted">{live ? "The calculation has not ended. Values of the last finished iteration are in the table below." : "The calculation did not reach its end, so it has no result."}</p>
          ) : (
            <div className="stack">
              <Facts
                items={[
                  { label: "Outcome", value: end.result === "converged" ? (phonons ? "Every displaced cell converged; phonons made" : "Converged") : end.result === "not_converged" ? "Not converged: the iterations were used up" : "Stopped" },
                  { label: "Total energy", value: end.energy == null ? "–" : <span className="num">{end.energy} Ry</span> },
                  { label: "Fermi energy", value: end.fermi_energy == null ? "–" : <span className="num">{end.fermi_energy} Ry</span> },
                  { label: "Band gap", value: end.gap_ev == null ? "–" : <span className="num">{end.gap_ev} eV</span> },
                  ...(end.moment == null ? [] : [{ label: "Spin moment of the cell", value: <span className="num">{end.moment} μB</span> }]),
                  { label: "Iterations", value: <span className="num">{data.iterations}</span> },
                ]}
              />
              <p className="muted">
                {phonons ? "Energy, Fermi energy and gap are those of the displaced supercell calculated last, not of the crystal at rest. " : ""}Read from the last iteration in case.scf.{end.result === "converged" ? "" : " The values of a cycle that has not converged are not results."} The gap is
                the one of the k-mesh of the calculation.
              </p>
            </div>
          )}
        </Panel>
      </div>
      {data.spheres != null && (
        <Panel title="Spheres and nearest neighbours">
          <div className="stack">
            <p className="muted">
              The spheres this calculation ran with, as its initialisation checked them with nn before the symmetry was set up (neighbours up to {data.spheres.factor} × the nearest
              distance){job.volume_options == null ? "" : gridded ? "; on a grid of volumes and ratios, at the point initialised last" : shaped ? "; in a series of ratios c/a, at the ratio initialised last" : "; in a series of volumes, at the volume initialised last"}. No spheres overlap: a calculation whose spheres overlap ends there.
            </p>
            {data.spheres.warnings.map((text) => (
              <p key={text} className="notice notice--warning">
                {text}
              </p>
            ))}
            <NeighbourTable found={data.spheres} />
          </div>
        </Panel>
      )}
      <Panel title="Details">
        <div className="tabs" role="tablist" aria-label="Details of the calculation">
          {TABS.filter((entry) => (entry.id !== "bands" || bandsOptions !== null) && (entry.id !== "dos" || dosOptions !== null) && (entry.id !== "optics" || opticsOptions !== null) && (entry.id !== "eos" || series) && (entry.id !== "positions" || relaxed) && (entry.id !== "phonons" || phonons)).map((entry) => (
            <button
              key={entry.id}
              type="button"
              role="tab"
              id={`job-tab-${entry.id}`}
              aria-selected={shownTab === entry.id}
              aria-controls="job-tabpanel"
              className="tabs__tab"
              onClick={() => setTab(entry.id)}
            >
              {entry.id === "eos" && gridded ? "Volume and c/a" : entry.id === "eos" && shaped ? `Cell shape (${job.volume_options?.[0] === "-boa" ? "b/a" : "c/a"})` : entry.label}
            </button>
          ))}
        </div>
        <div role="tabpanel" id="job-tabpanel" aria-labelledby={`job-tab-${shownTab}`} className="tabs__panel">
          {shownTab === "eos" && (gridded ? <SurfacePanel detail={data} live={live} /> : shaped ? <ShapePanel detail={data} live={live} /> : <EosPanel detail={data} live={live} />)}
          {shownTab === "positions" && <PositionsPanel detail={data} live={live} />}
          {shownTab === "phonons" && <PhononPanel key={job.state} detail={data} live={live} />}
          {shownTab === "convergence" && <Convergence detail={data} />}
          {shownTab === "bands" && <BandPlot key={`${job.state}-${job.post_runs ?? 0}`} jobId={job.id} done={!live} />}
          {shownTab === "dos" && <DosPlot key={`${job.state}-${job.post_runs ?? 0}`} jobId={job.id} done={!live} />}
          {shownTab === "optics" && <OpticsPlot key={`${job.state}-${job.post_runs ?? 0}`} jobId={job.id} done={!live} />}
          {shownTab === "output" && <Log jobId={job.id} live={live} />}
          {shownTab === "files" && <Files jobId={job.id} live={live} />}
        </div>
      </Panel>
      {alike !== null && (
        <NewCalculationDialog
          projects={(projects ?? []).filter((entry) => !entry.archived)}
          projectId={alike.projectId}
          template={alike}
          onClose={() => setAlike(null)}
          onSubmitted={(made) => {
            navigate(routes.job(made.job.id));
          }}
        />
      )}
      {asking && (
        <PostProcessDialog
          job={data}
          onClose={() => setAsking(false)}
          onAsked={(asked) => {
            notify("success", `“${asked.job.name}” makes what was asked for`);
            reload();
          }}
        />
      )}
      <JobActionDialog
        pending={pending}
        onClose={() => setPending(null)}
        onDone={(kind) => {
          if (kind === "delete") navigate(routes.jobs);
          else detail.reload();
        }}
      />
    </div>
  );
}
