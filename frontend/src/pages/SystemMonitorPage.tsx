import { CircleCheck, CircleX } from "lucide-react";
import { CpuHistoryChart, MemoryHistoryChart } from "../components/ResourceCharts";
import { Meter } from "../components/ui/Charts";
import { Facts, PageHeader, Panel } from "../components/ui/Panel";
import { ErrorState, LoadingState } from "../components/ui/States";
import { StatusBadge } from "../components/ui/Status";
import { formatBytes, formatFixed, formatPercent, formatTime } from "../lib/format";
import { POLL_INTERVAL_MS, useResources } from "../state/contexts";
import type { Resources } from "../types/api";

function Processor({ resources }: { resources: Resources }) {
  const { cpu, usage } = resources;
  return (
    <Panel title="Processor">
      <div className="stack">
        <Facts
          items={[
            { label: "Model", value: cpu.model },
            { label: "Vendor", value: cpu.vendor },
            { label: "Architecture", value: cpu.architecture },
            { label: "Sockets", value: cpu.sockets },
            { label: "Physical cores", value: cpu.physical_cores },
            { label: "Logical cores", value: cpu.logical_cores },
            { label: "Frequency", value: cpu.frequency_mhz === null ? "not accessible" : `${formatFixed(cpu.frequency_mhz, 0)} MHz` },
            { label: "SIMD", value: cpu.simd.length > 0 ? cpu.simd.join(", ") : "none reported" },
            { label: "Load average (1, 5, 15 min)", value: usage.load_average.map((value) => formatFixed(value, 2)).join(" · ") },
          ]}
        />
        <h3>System-wide utilisation</h3>
        <CpuHistoryChart />
        <h3>Per logical core</h3>
        {usage.per_core_percent.length === 0 ? (
          <p className="muted">Per-core utilisation is available from the second measurement on.</p>
        ) : (
          <div className="cores">
            {usage.per_core_percent.map((percent, core) => (
              <Meter key={core} label={`Core ${core}`} fraction={percent / 100} text={formatPercent(percent)} />
            ))}
          </div>
        )}
      </div>
    </Panel>
  );
}

function Memory({ resources }: { resources: Resources }) {
  const { memory, usage } = resources;
  const used = memory.total_bytes - memory.available_bytes;
  const swapUsed = memory.swap_total_bytes - memory.swap_free_bytes;
  return (
    <Panel title="Memory">
      <div className="stack">
        <Facts
          items={[
            { label: "Total (installed)", value: formatBytes(memory.total_bytes) },
            { label: "Available", value: formatBytes(memory.available_bytes) },
            {
              label: "Limit (cgroup)",
              value: memory.limit_bytes === null ? "none — the whole system memory can be used" : formatBytes(memory.limit_bytes),
            },
            { label: "Swap", value: memory.swap_total_bytes === 0 ? "none configured" : `${formatBytes(swapUsed)} used of ${formatBytes(memory.swap_total_bytes)}` },
          ]}
        />
        <Meter label="System memory in use" fraction={used / memory.total_bytes} text={`${formatBytes(used)} of ${formatBytes(memory.total_bytes)}`} />
        {memory.swap_total_bytes > 0 && (
          <Meter label="Swap in use" fraction={swapUsed / memory.swap_total_bytes} text={`${formatBytes(swapUsed)} of ${formatBytes(memory.swap_total_bytes)}`} />
        )}
        <MemoryHistoryChart />
        <h3>WienX process</h3>
        <Facts
          items={[
            { label: "Resident memory (RSS)", value: formatBytes(usage.process_rss_bytes) },
            { label: "Threads", value: usage.process_threads },
          ]}
        />
        <p className="muted">
          The chart and meters above the heading describe the whole system; these two values describe the WienX backend
          process only. Per-job usage does not exist because there is no calculation engine yet.
        </p>
      </div>
    </Panel>
  );
}

function Hardware({ resources }: { resources: Resources }) {
  return (
    <div className="grid grid--2">
      <Panel title="Storage">
        {resources.disks.length === 0 ? (
          <p className="muted">No storage locations reported.</p>
        ) : (
          <div className="stack">
            {resources.disks.map((disk) => (
              <div key={`${disk.purpose}:${disk.path}`} className="stack stack--tight">
                <Meter
                  label={disk.purpose}
                  fraction={disk.total_bytes > 0 ? (disk.total_bytes - disk.available_bytes) / disk.total_bytes : null}
                  text={`${formatBytes(disk.available_bytes)} free of ${formatBytes(disk.total_bytes)}`}
                />
                <code className="muted">{disk.path}</code>
              </div>
            ))}
          </div>
        )}
      </Panel>
      <Panel title="NUMA nodes">
        {resources.numa.length === 0 ? (
          <p className="muted">No NUMA topology reported.</p>
        ) : (
          <div className="table-wrap">
            <table className="table">
              <thead>
                <tr>
                  <th scope="col">Node</th>
                  <th scope="col">CPUs</th>
                  <th scope="col" className="table__num">
                    Memory
                  </th>
                </tr>
              </thead>
              <tbody>
                {resources.numa.map((node) => (
                  <tr key={node.id}>
                    <th scope="row">{node.id}</th>
                    <td className="mono">{node.cpus}</td>
                    <td className="table__num num">{node.memory_total_bytes === null ? "unknown" : formatBytes(node.memory_total_bytes)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}
      </Panel>
      <Panel title="GPUs">
        {resources.gpus.length === 0 ? (
          <p className="muted">No GPU detected. WienX does not use GPUs in this version.</p>
        ) : (
          <ul className="plain-list">
            {resources.gpus.map((gpu) => (
              <li key={gpu.name}>{gpu.name}</li>
            ))}
          </ul>
        )}
      </Panel>
      <Panel title="Libraries">
        {resources.libraries.length === 0 ? (
          <p className="muted">No libraries reported.</p>
        ) : (
          <ul className="plain-list">
            {resources.libraries.map((library) => (
              <li key={library.name} className="row">
                {library.found ? (
                  <StatusBadge tone="success" icon={<CircleCheck size={14} aria-hidden />}>
                    Found
                  </StatusBadge>
                ) : (
                  <StatusBadge tone="neutral" icon={<CircleX size={14} aria-hidden />}>
                    Not found
                  </StatusBadge>
                )}
                <span>
                  <strong>{library.name}</strong> <span className="muted">{library.detail}</span>
                </span>
              </li>
            ))}
          </ul>
        )}
      </Panel>
    </div>
  );
}

export function SystemMonitorPage() {
  const { latest, error } = useResources();
  return (
    <div className="page">
      <PageHeader
        title="System Monitor"
        description={`Hardware detected by the backend and utilisation measured every ${POLL_INTERVAL_MS / 1000} s while the application is open. History is kept in memory only and starts when the application starts.`}
      />
      {latest === null && error === null && <LoadingState label="Taking the first measurement…" />}
      {error !== null && <ErrorState title="Resources could not be read" error={error} />}
      {latest !== null && (
        <>
          <p className="muted">
            Last measured at {formatTime(latest.measured_at)}.
          </p>
          <div className="grid grid--2">
            <Processor resources={latest} />
            <Memory resources={latest} />
          </div>
          <Hardware resources={latest} />
        </>
      )}
    </div>
  );
}
