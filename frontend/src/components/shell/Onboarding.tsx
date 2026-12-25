import { CircleCheck, CircleX } from "lucide-react";
import { useState } from "react";
import { formatBytes } from "../../lib/format";
import { useApp, useResources } from "../../state/contexts";
import { Button } from "../ui/Button";
import { Dialog } from "../ui/Dialog";
import { Facts } from "../ui/Panel";
import { ErrorState, LoadingState } from "../ui/States";
import { StatusBadge } from "../ui/Status";

const STEPS = ["Welcome", "Environment", "Get started"] as const;

function Welcome() {
  const { backend } = useApp();
  return (
    <div className="stack">
      <p className="onboarding__lead">
        WienX Studio is the desktop workspace of WienX, an electronic-structure platform under development.
      </p>
      <p>
        This version lets you manage projects, build, import, inspect and validate crystal structures, and run a
        self-consistent calculation without spin polarisation from a WIEN2k struct file (Job Manager). The calculation
        engine is <strong>experimental</strong>: band structures, densities of states, forces and spin polarisation
        cannot be computed yet, and the application never shows made-up results in their place. The Validation page
        lists what is implemented and what has been checked against WIEN2k.
      </p>
      <p className="muted">
        {backend.phase === "ok" ? `Version ${backend.health.version} · data directory ${backend.health.data_dir}` : "Backend not connected."}
      </p>
    </div>
  );
}

function Environment() {
  const { latest, error } = useResources();
  if (latest === null) {
    return error === null ? <LoadingState label="Inspecting this machine…" /> : <ErrorState title="The environment could not be inspected" error={error} />;
  }
  const { cpu, memory } = latest;
  return (
    <div className="stack">
      <p>This is what the backend detected on this machine.</p>
      <Facts
        items={[
          { label: "Processor", value: cpu.model },
          { label: "Cores", value: `${cpu.physical_cores} physical, ${cpu.logical_cores} logical, ${cpu.sockets} socket${cpu.sockets === 1 ? "" : "s"}` },
          { label: "SIMD", value: cpu.simd.length > 0 ? cpu.simd.join(", ") : "none reported" },
          { label: "Memory", value: `${formatBytes(memory.total_bytes)} total, ${formatBytes(memory.available_bytes)} available` },
          { label: "Memory limit", value: memory.limit_bytes === null ? "none (no cgroup limit)" : formatBytes(memory.limit_bytes) },
          { label: "GPUs", value: latest.gpus.length > 0 ? latest.gpus.map((gpu) => gpu.name).join(", ") : "none detected" },
        ]}
      />
      <h3>Storage</h3>
      <ul className="plain-list">
        {latest.disks.map((disk) => (
          <li key={`${disk.purpose}:${disk.path}`}>
            {disk.purpose}: <code>{disk.path}</code> — {formatBytes(disk.available_bytes)} free of {formatBytes(disk.total_bytes)}
          </li>
        ))}
        {latest.disks.length === 0 && <li className="muted">No storage locations reported.</li>}
      </ul>
      <h3>Libraries</h3>
      <ul className="plain-list">
        {latest.libraries.map((library) => (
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
        {latest.libraries.length === 0 && <li className="muted">No libraries reported.</li>}
      </ul>
    </div>
  );
}

function GetStarted() {
  return (
    <div className="stack">
      <p>A project keeps one crystal structure and, later, the calculations made for it.</p>
      <ul className="plain-list">
        <li>Create a project, then open Structure Studio to import a CIF or WIEN2k struct file or to build a cell by hand.</li>
        <li>Every structure is checked by the backend; warnings explain what they mean for a calculation.</li>
        <li>Press <kbd>Ctrl K</kbd> anywhere to search commands.</li>
        <li>This introduction can be reopened with the help button in the header.</li>
      </ul>
    </div>
  );
}

interface OnboardingProps {
  /** Called when the introduction is finished or skipped. */
  onDone: (createProject: boolean) => void;
}

export function Onboarding({ onDone }: OnboardingProps) {
  const [step, setStep] = useState(0);
  const last = step === STEPS.length - 1;

  return (
    <Dialog
      title={`Welcome to WienX Studio — ${STEPS[step] ?? ""}`}
      size="lg"
      onClose={() => onDone(false)}
      footer={
        <>
          <span className="muted onboarding__progress" aria-live="polite">
            Step {step + 1} of {STEPS.length}
          </span>
          <Button variant="ghost" onClick={() => onDone(false)}>
            Skip
          </Button>
          {step > 0 && <Button onClick={() => setStep(step - 1)}>Back</Button>}
          {!last && (
            <Button variant="primary" onClick={() => setStep(step + 1)}>
              Next
            </Button>
          )}
          {last && (
            <>
              <Button onClick={() => onDone(false)}>Finish</Button>
              <Button variant="primary" onClick={() => onDone(true)}>
                Finish and create a project
              </Button>
            </>
          )}
        </>
      }
    >
      {step === 0 && <Welcome />}
      {step === 1 && <Environment />}
      {step === 2 && <GetStarted />}
    </Dialog>
  );
}
