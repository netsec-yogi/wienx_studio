import { useState, type SubmitEvent } from "react";
import { navigate, routes } from "../../lib/router";
import { useApp } from "../../state/contexts";
import type { Project } from "../../types/api";
import { Button } from "../ui/Button";
import { ConfirmDialog, Dialog } from "../ui/Dialog";
import { TextField } from "../ui/Field";

interface DetailsFormProps {
  title: string;
  submitLabel: string;
  initial: { name: string; material: string; description: string };
  onSubmit: (values: { name: string; material: string; description: string }) => Promise<boolean>;
  onClose: () => void;
}

function DetailsDialog({ title, submitLabel, initial, onSubmit, onClose }: DetailsFormProps) {
  const [name, setName] = useState(initial.name);
  const [material, setMaterial] = useState(initial.material);
  const [description, setDescription] = useState(initial.description);
  const [touched, setTouched] = useState(false);
  const [busy, setBusy] = useState(false);
  const nameError = name.trim().length === 0 ? "A project needs a name." : null;

  const submit = async (event: SubmitEvent) => {
    event.preventDefault();
    setTouched(true);
    if (nameError !== null) return;
    setBusy(true);
    const done = await onSubmit({ name: name.trim(), material: material.trim(), description: description.trim() });
    setBusy(false);
    if (done) onClose();
  };

  return (
    <Dialog title={title} onClose={onClose}>
      <form className="stack" onSubmit={(event) => void submit(event)} noValidate>
        <TextField label="Name" value={name} onChange={setName} error={touched ? nameError : null} autoFocus required />
        <TextField label="Material or system" value={material} onChange={setMaterial} hint="Optional, e.g. the compound being studied." />
        <TextField label="Description" value={description} onChange={setDescription} hint="Optional." />
        <div className="row row--end">
          <Button onClick={onClose}>Cancel</Button>
          <Button type="submit" variant="primary" busy={busy}>
            {submitLabel}
          </Button>
        </div>
      </form>
    </Dialog>
  );
}

export function CreateProjectDialog({ onClose }: { onClose: () => void }) {
  const { createProject, setCurrentProjectId, notify } = useApp();
  return (
    <DetailsDialog
      title="Create project"
      submitLabel="Create project"
      initial={{ name: "", material: "", description: "" }}
      onClose={onClose}
      onSubmit={async (values) => {
        const project = await createProject(values);
        if (project === null) return false;
        setCurrentProjectId(project.id);
        notify("success", `Project “${project.name}” created`);
        navigate(routes.project(project.id));
        return true;
      }}
    />
  );
}

export function EditProjectDialog({ project, onClose }: { project: Project; onClose: () => void }) {
  const { patchProject } = useApp();
  return (
    <DetailsDialog
      title={`Rename or edit “${project.name}”`}
      submitLabel="Save"
      initial={{ name: project.name, material: project.material, description: project.description }}
      onClose={onClose}
      onSubmit={async (values) => (await patchProject(project.id, values)) !== null}
    />
  );
}

export function DuplicateProjectDialog({ project, onClose }: { project: Project; onClose: () => void }) {
  const { duplicateProject, notify } = useApp();
  const [name, setName] = useState(`${project.name} copy`);
  const [busy, setBusy] = useState(false);
  const error = name.trim().length === 0 ? "The copy needs a name." : null;

  const submit = async (event: SubmitEvent) => {
    event.preventDefault();
    if (error !== null) return;
    setBusy(true);
    const copy = await duplicateProject(project.id, name.trim());
    setBusy(false);
    if (copy !== null) {
      notify("success", `Project duplicated as “${copy.name}”`);
      onClose();
    }
  };

  return (
    <Dialog title={`Duplicate “${project.name}”`} size="sm" onClose={onClose}>
      <form className="stack" onSubmit={(event) => void submit(event)} noValidate>
        <TextField label="Name of the copy" value={name} onChange={setName} error={error} autoFocus required />
        <div className="row row--end">
          <Button onClick={onClose}>Cancel</Button>
          <Button type="submit" variant="primary" busy={busy}>
            Duplicate
          </Button>
        </div>
      </form>
    </Dialog>
  );
}

export function DeleteProjectDialog({ project, onClose, onDeleted }: { project: Project; onClose: () => void; onDeleted?: () => void }) {
  const { deleteProject } = useApp();
  const [busy, setBusy] = useState(false);
  return (
    <ConfirmDialog
      title={`Delete “${project.name}”?`}
      confirmLabel="Move to trash"
      danger
      busy={busy}
      onCancel={onClose}
      onConfirm={() => {
        setBusy(true);
        void deleteProject(project.id).then((deleted) => {
          setBusy(false);
          if (deleted) {
            onClose();
            onDeleted?.();
          }
        });
      }}
    >
      <p>
        The project folder <code>{project.path}</code> is moved to the WienX trash folder. It is not erased, and the
        location it was moved to is shown afterwards.
      </p>
    </ConfirmDialog>
  );
}
