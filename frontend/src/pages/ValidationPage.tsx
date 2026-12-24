import { CircleCheck, CircleDashed, CircleX, Play } from "lucide-react";
import { useEffect } from "react";
import { FeatureTable, groupByArea } from "../components/FeatureTable";
import { Button } from "../components/ui/Button";
import { Facts, PageHeader, Panel } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { StatusBadge } from "../components/ui/Status";
import { formatDateTime, formatFixed, formatScientific } from "../lib/format";
import { useAsyncData } from "../lib/useAsyncData";
import { api } from "../services/api";
import { useApp } from "../state/contexts";
import type { Verification } from "../types/api";

function TestStatus({ status }: { status: "passed" | "failed" }) {
  return status === "passed" ? (
    <StatusBadge tone="success" icon={<CircleCheck size={14} aria-hidden />}>
      Passed
    </StatusBadge>
  ) : (
    <StatusBadge tone="error" icon={<CircleX size={14} aria-hidden />}>
      Failed
    </StatusBadge>
  );
}

function VerificationResult({ result }: { result: Verification }) {
  const failed = result.tests.filter((test) => test.status === "failed").length;
  const passed = result.tests.length - failed;
  const when = formatDateTime(result.started_at);
  return (
    <div className="stack">
      <Facts
        items={[
          { label: "Numerical backend", value: result.backend },
          { label: "Executed", value: when },
          { label: "Duration", value: `${formatFixed(result.duration_ms, 1)} ms` },
          { label: "Outcome", value: `${passed} passed, ${failed} failed, ${result.tests.length} in total` },
        ]}
      />
      <div className="table-wrap">
        <table className="table">
          <caption className="sr-only">Numerical verification tests</caption>
          <thead>
            <tr>
              <th scope="col">Test</th>
              <th scope="col">Quantity</th>
              <th scope="col">Status</th>
              <th scope="col" className="table__num">
                Measured
              </th>
              <th scope="col" className="table__num">
                Tolerance
              </th>
              <th scope="col">Backend</th>
              <th scope="col">Executed</th>
            </tr>
          </thead>
          <tbody>
            {result.tests.map((test) => (
              <tr key={test.id}>
                <th scope="row">
                  {test.name}
                  <div className="table__sub">{test.description}</div>
                </th>
                <td>{test.quantity}</td>
                <td>
                  <TestStatus status={test.status} />
                </td>
                <td className="table__num num mono">{formatScientific(test.measured)}</td>
                <td className="table__num num mono">{formatScientific(test.tolerance)}</td>
                <td>{result.backend}</td>
                <td>{when}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}

export function ValidationPage() {
  const { verification, loadVerification, runVerification } = useApp();
  const features = useAsyncData(api.features);
  const running = verification.phase === "running";

  useEffect(() => {
    if (verification.phase === "idle") void loadVerification();
  }, [verification.phase, loadVerification]);

  return (
    <div className="page">
      <PageHeader
        title="Validation"
        description="Numerical self-tests executed by the backend on this machine, and the status of every feature. A test is shown as passed only when it was actually executed and its measured value is within tolerance."
        actions={
          <Button variant="primary" icon={<Play size={15} aria-hidden />} busy={running} onClick={() => void runVerification()}>
            {running ? "Running verification…" : "Run numerical verification"}
          </Button>
        }
      />

      <Panel title="Numerical verification">
        {(verification.phase === "idle" || verification.phase === "loading") && <LoadingState label="Reading the last verification…" />}
        {running && verification.result === null && <LoadingState label="Running the numerical verification…" />}
        {verification.phase === "error" && (
          <ErrorState title="The verification could not be read or run" error={verification.error} onRetry={() => void loadVerification()} />
        )}
        {verification.phase === "ready" && verification.result === null && (
          <EmptyState icon={<CircleDashed size={26} aria-hidden />} title="Not executed">
            <p>The numerical verification has not been run in this backend session, so there is nothing to report.</p>
          </EmptyState>
        )}
        {verification.result !== null && verification.phase !== "error" && <VerificationResult result={verification.result} />}
      </Panel>

      <Panel title="Feature matrix">
        {features.loading && <LoadingState label="Reading the feature matrix…" />}
        {features.error !== null && <ErrorState title="The feature matrix could not be read" error={features.error} onRetry={features.reload} />}
        {features.data !== null && features.data.length === 0 && (
          <EmptyState icon={<CircleDashed size={26} aria-hidden />} title="The backend lists no features" />
        )}
        {features.data !== null && (
          <div className="stack">
            {groupByArea(features.data).map((group) => (
              <section key={group.area} className="stack stack--tight">
                <h3>{group.area}</h3>
                <FeatureTable features={group.features} caption={`Features in the area ${group.area}`} />
              </section>
            ))}
          </div>
        )}
      </Panel>
    </div>
  );
}
