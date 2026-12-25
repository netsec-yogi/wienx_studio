import { Atom, CircleCheck, Cpu, LoaderCircle, MemoryStick, ServerOff } from "lucide-react";
import { formatBytes, formatPercent } from "../../lib/format";
import { useApp, useResources } from "../../state/contexts";

function BackendIndicator() {
  const { backend } = useApp();
  if (backend.phase === "ok") {
    return (
      <span className="statusbar__item">
        <CircleCheck size={13} aria-hidden /> Backend: <strong>connected</strong>
      </span>
    );
  }
  if (backend.phase === "connecting") {
    return (
      <span className="statusbar__item">
        <LoaderCircle size={13} className="spin" aria-hidden /> Backend: <strong>connecting…</strong>
      </span>
    );
  }
  return (
    <span className="statusbar__item">
      <ServerOff size={13} aria-hidden /> Backend: <strong>unavailable</strong>
    </span>
  );
}

export function StatusBar() {
  const { backend } = useApp();
  const { latest } = useResources();
  const live = backend.phase === "ok" ? latest : null;
  const used = live === null ? null : live.memory.total_bytes - live.memory.available_bytes;

  return (
    <footer className="statusbar" aria-label="Status bar">
      <span role="status">
        <BackendIndicator />
      </span>
      <span className="statusbar__item" title="Self-consistent calculations without spin polarisation; see the Validation page for what has been checked">
        <Atom size={13} aria-hidden /> Calculation engine: <strong>SCF, experimental</strong>
      </span>
      <span className="statusbar__spacer" />
      <span className="statusbar__item num" title="System-wide CPU utilisation">
        <Cpu size={13} aria-hidden /> CPU: <strong>{live === null ? "–" : formatPercent(live.usage.cpu_percent)}</strong>
      </span>
      <span className="statusbar__item num" title="System memory in use (total − available)">
        <MemoryStick size={13} aria-hidden /> RAM:{" "}
        <strong>{live === null || used === null ? "–" : `${formatBytes(used)} / ${formatBytes(live.memory.total_bytes)}`}</strong>
      </span>
      <span className="statusbar__item">{backend.phase === "ok" ? `WienX ${backend.health.version}` : "WienX"}</span>
    </footer>
  );
}
