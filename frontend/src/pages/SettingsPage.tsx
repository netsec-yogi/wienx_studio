import { Search } from "lucide-react";
import { useState, type ReactNode } from "react";
import { Button } from "../components/ui/Button";
import { SelectField, TextField } from "../components/ui/Field";
import { PageHeader, Panel } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { editableNumber, formatBytes, parseNumber } from "../lib/format";
import { useApp, useResources } from "../state/contexts";
import type { DensitySetting, ExecutionProfile, Settings, ThemeSetting } from "../types/api";

const GIB = 1024 ** 3;

const THEMES: readonly { value: ThemeSetting; label: string }[] = [
  { value: "system", label: "Follow the system" },
  { value: "light", label: "Light" },
  { value: "dark", label: "Dark" },
];

const DENSITIES: readonly { value: DensitySetting; label: string }[] = [
  { value: "standard", label: "Standard" },
  { value: "comfortable", label: "Comfortable" },
  { value: "compact", label: "Compact" },
];

const PROFILES: readonly { value: ExecutionProfile; label: string }[] = [
  { value: "safe", label: "Safe" },
  { value: "balanced", label: "Balanced" },
  { value: "performance", label: "Performance" },
  { value: "custom", label: "Custom" },
];

interface NumberSettingProps {
  label: string;
  unit?: string;
  hint: string;
  /** Text shown for the stored value; empty for "not set". */
  initial: string;
  /** Returns an error message, or null and saves. */
  commit: (text: string) => string | null;
}

/** A numeric setting is saved when the field is left or Enter is pressed. */
function NumberSetting({ label, unit, hint, initial, commit }: NumberSettingProps) {
  const [draft, setDraft] = useState(initial);
  const [error, setError] = useState<string | null>(null);
  const apply = () => {
    if (draft.trim() === initial) {
      setError(null);
      return;
    }
    setError(commit(draft));
  };
  return (
    <TextField
      label={label}
      unit={unit}
      hint={hint}
      value={draft}
      numeric
      error={error}
      onChange={setDraft}
      onBlur={apply}
      onKeyDown={(event) => {
        if (event.key === "Enter") apply();
      }}
    />
  );
}

interface Entry {
  id: string;
  group: string;
  /** Text the search looks at. */
  text: string;
  control: ReactNode;
}

function useEntries(settings: Settings, save: (patch: Partial<Settings>) => void): Entry[] {
  const { latest } = useResources();
  const cores = latest?.cpu.logical_cores ?? null;
  const total = latest?.memory.total_bytes ?? null;

  return [
    {
      id: "theme",
      group: "Appearance",
      text: "theme light dark system colour appearance",
      control: <SelectField label="Theme" value={settings.theme} options={THEMES} onChange={(theme) => save({ theme })} />,
    },
    {
      id: "density",
      group: "Appearance",
      text: "interface density compact comfortable standard spacing",
      control: (
        <SelectField
          label="Interface density"
          value={settings.density}
          options={DENSITIES}
          onChange={(density) => save({ density })}
          hint="Changes the height of controls and table rows."
        />
      ),
    },
    {
      id: "execution_profile",
      group: "Execution",
      text: "execution profile safe balanced performance custom",
      control: (
        <SelectField
          label="Execution profile"
          value={settings.execution_profile}
          options={PROFILES}
          onChange={(execution_profile) => save({ execution_profile })}
          hint="Given to the engine as the number of threads of every calculation started from now on. Empty: all cores."
        />
      ),
    },
    {
      id: "thread_budget",
      group: "Execution",
      text: "thread budget threads cores parallel cpu",
      control: (
        <NumberSetting
          key={`threads:${settings.thread_budget ?? ""}`}
          label="Thread budget"
          unit="threads"
          hint={`Leave empty for automatic.${cores === null ? "" : ` This machine has ${cores} logical cores.`}`}
          initial={settings.thread_budget === null ? "" : String(settings.thread_budget)}
          commit={(text) => {
            if (text.trim() === "") {
              save({ thread_budget: null });
              return null;
            }
            const value = parseNumber(text);
            if (value === null || !Number.isInteger(value) || value < 1) return "Enter a whole number of at least 1, or leave the field empty.";
            save({ thread_budget: value });
            return null;
          }}
        />
      ),
    },
    {
      id: "concurrent_jobs",
      group: "Execution",
      text: "calculations at the same time concurrent jobs parallel queue",
      control: (
        <NumberSetting
          key={`concurrent:${settings.concurrent_jobs}`}
          label="Calculations at the same time"
          unit="calculations"
          hint="The others wait. A calculation starts beside others once the one started before it has finished an iteration and the free memory covers what it is expected to need. The threads (the budget above, else all cores) are shared out evenly between them when a calculation is submitted; calculations that run are not touched by a change."
          initial={String(settings.concurrent_jobs)}
          commit={(text) => {
            const value = parseNumber(text);
            if (value === null || !Number.isInteger(value) || value < 1 || value > 64) return "Enter a whole number from 1 to 64.";
            save({ concurrent_jobs: value });
            return null;
          }}
        />
      ),
    },
    {
      id: "memory_limit",
      group: "Execution",
      text: "memory limit ram budget gib",
      control: (
        <NumberSetting
          key={`memory:${settings.memory_limit_bytes ?? ""}`}
          label="Memory limit"
          unit="GiB"
          hint={`The most all calculations together may hold. One that does not fit beside the others waits; one that exceeds it alone is ended. Leave empty for no limit other than the machine.${total === null ? "" : ` This machine has ${formatBytes(total)} installed.`}`}
          initial={settings.memory_limit_bytes === null ? "" : editableNumber(settings.memory_limit_bytes / GIB, 3)}
          commit={(text) => {
            if (text.trim() === "") {
              save({ memory_limit_bytes: null });
              return null;
            }
            const value = parseNumber(text);
            if (value === null || value <= 0) return "Enter a positive number of GiB, or leave the field empty.";
            save({ memory_limit_bytes: Math.round(value * GIB) });
            return null;
          }}
        />
      ),
    },
    {
      id: "symmetry_tolerance",
      group: "Structure analysis",
      text: "symmetry tolerance angstrom structure analysis",
      control: (
        <NumberSetting
          key={`tolerance:${settings.symmetry_tolerance}`}
          label="Symmetry tolerance"
          unit="Å"
          hint="Largest displacement for which two positions count as symmetry-equivalent when the symmetry is analysed."
          initial={String(settings.symmetry_tolerance)}
          commit={(text) => {
            const value = parseNumber(text);
            if (value === null || value <= 0) return "Enter a positive length in ångström.";
            save({ symmetry_tolerance: value });
            return null;
          }}
        />
      ),
    },
  ];
}

function SettingsForm({ settings }: { settings: Settings }) {
  const { updateSettings, notify, openOnboarding, backend } = useApp();
  const [query, setQuery] = useState("");
  const save = (patch: Partial<Settings>) => {
    void updateSettings(patch).then((saved) => {
      if (saved) notify("success", "Settings saved");
    });
  };
  const entries = useEntries(settings, save);
  const needle = query.trim().toLowerCase();
  const visible = entries.filter((entry) => needle === "" || `${entry.group} ${entry.text}`.toLowerCase().includes(needle));
  const groups = [...new Set(visible.map((entry) => entry.group))];

  return (
    <>
      <div className="toolbar" role="search">
        <label className="search">
          <Search size={14} aria-hidden />
          <span className="sr-only">Search settings</span>
          <input type="search" placeholder="Search settings" value={query} onChange={(event) => setQuery(event.target.value)} />
        </label>
      </div>
      {groups.length === 0 && (
        <EmptyState icon={<Search size={26} aria-hidden />} title="No setting matches">
          <p>Nothing matches “{query}”.</p>
        </EmptyState>
      )}
      {groups.map((group) => (
        <Panel key={group} title={group}>
          <div className="settings-grid">
            {visible
              .filter((entry) => entry.group === group)
              .map((entry) => (
                <div key={entry.id}>{entry.control}</div>
              ))}
          </div>
        </Panel>
      ))}
      {needle === "" && (
        <Panel title="About">
          <div className="stack">
            <p>
              {backend.phase === "ok" ? (
                <>
                  WienX {backend.health.version}. Data directory: <code>{backend.health.data_dir}</code>
                </>
              ) : (
                "Backend not connected."
              )}
            </p>
            <div className="row">
              <Button onClick={openOnboarding}>Show the introduction again</Button>
            </div>
          </div>
        </Panel>
      )}
    </>
  );
}

export function SettingsPage() {
  const { settings, settingsError, retryBackend } = useApp();
  return (
    <div className="page">
      <PageHeader title="Settings" description="Changes are saved to the backend immediately." />
      {settings === null && settingsError === null && <LoadingState label="Loading settings…" />}
      {settings === null && settingsError !== null && (
        <ErrorState title="The settings could not be loaded" error={settingsError} onRetry={retryBackend} />
      )}
      {settings !== null && <SettingsForm settings={settings} />}
    </div>
  );
}
