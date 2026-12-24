import { formatBytes, formatPercent } from "../lib/format";
import { POLL_INTERVAL_MS, useResources } from "../state/contexts";
import { TimeSeriesChart } from "./ui/Charts";

const INTERVAL = POLL_INTERVAL_MS / 1000;

export function CpuHistoryChart({ height }: { height?: number }) {
  const { history } = useResources();
  return (
    <TimeSeriesChart
      title="System-wide CPU utilisation"
      series={[{ label: "System CPU", values: history.map((sample) => sample.cpuPercent) }]}
      min={0}
      max={100}
      format={formatPercent}
      intervalSeconds={INTERVAL}
      height={height}
    />
  );
}

export function MemoryHistoryChart({ height }: { height?: number }) {
  const { history, latest } = useResources();
  return (
    <TimeSeriesChart
      title="Memory in use: whole system and the WienX process"
      series={[
        { label: "System (total − available)", values: history.map((sample) => sample.memoryUsedBytes) },
        { label: "WienX process (RSS)", values: history.map((sample) => sample.processRssBytes), color: "secondary" },
      ]}
      min={0}
      max={latest?.memory.total_bytes ?? 1}
      format={formatBytes}
      intervalSeconds={INTERVAL}
      height={height}
    />
  );
}
