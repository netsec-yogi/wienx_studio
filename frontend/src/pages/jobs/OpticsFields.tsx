import { SelectField, TextField } from "../../components/ui/Field";
import { opticsErrors, type OpticsChoice } from "../../lib/jobs";

const WANTED = [
  { value: "no", label: "No" },
  { value: "yes", label: "Yes" },
] as const;

interface Props {
  choice: OpticsChoice;
  onChange: (choice: OpticsChoice) => void;
  /** Whether the errors are shown yet. */
  touched: boolean;
}

/** The choices for the optical spectra, the same in a new calculation and for one that has converged. Nothing is computed here. */
export function OpticsFields({ choice, onChange, touched }: Props) {
  const errors = opticsErrors(choice);
  const shown = (error: string | null) => (touched ? error : null);
  const set = (part: Partial<OpticsChoice>) => onChange({ ...choice, ...part });
  return (
    <>
      <SelectField
        label="Optical spectra"
        value={choice.wanted}
        options={WANTED}
        onChange={(wanted) => set({ wanted })}
        hint="Dielectric function, conductivity, absorption, loss function, refraction and reflectivity from the transitions between the bands (optic, joint, kram) on a dense k-mesh of their own. Independent particles; for a metal with the plasma frequency, and with the Drude term if its damping is given; not with spin-orbit coupling."
      />
      {choice.wanted === "yes" && (
        <>
          <TextField
            label="k-points of the optical spectra"
            value={choice.kpoints}
            onChange={(kpoints) => set({ kpoints })}
            error={shown(errors.kpoints)}
            hint="In the whole Brillouin zone, 10 to 1000000. Nothing is assumed: spectra need a much denser mesh than the cycle, and the result must be tested with more k-points."
            required
            numeric
          />
          <TextField
            label="States of the optical spectra up to"
            value={choice.above}
            onChange={(above) => set({ above })}
            error={shown(errors.above)}
            hint="Ry above the Fermi energy, 0.5 to 50. Empty: 4 Ry. The spectra are complete up to this photon energy; the real part needs transitions well above the energies that are looked at."
            numeric
          />
          <TextField
            label="Broadening"
            value={choice.broadening}
            onChange={(broadening) => set({ broadening })}
            error={shown(errors.broadening)}
            hint="Lorentzian, in eV, 0 to 5. Empty: 0.1 eV."
            numeric
          />
          <TextField
            label="Shift of the transitions"
            value={choice.shift}
            onChange={(shift) => set({ shift })}
            error={shown(errors.shift)}
            hint="In eV, 0 to 20 (scissors operator). Empty: none. A correction chosen by the user for the gap of the functional; not for a metal."
            numeric
          />
          <TextField
            label="Damping of the Drude term"
            value={choice.drude}
            onChange={(drude) => set({ drude })}
            error={shown(errors.drude)}
            hint="For a metal, in eV, 0.001 to 5. Empty: the plasma frequency is calculated and shown, and the spectra hold the transitions between the bands only. A number: the electrons at the Fermi energy are added as a Drude term with the calculated plasma frequency and this damping. The damping is not calculated; it stands for the scattering of the electrons (often 0.05 to 0.2 eV). Not for a crystal with a gap."
            numeric
          />
          <TextField
            label="Finer mesh of the transitions"
            value={choice.finer}
            onChange={(finer) => set({ finer })}
            error={shown(errors.finer)}
            hint="A whole number from 2 to 15. Empty: the transitions are summed on the k-points above. A number M: they are summed on a mesh M times finer along each reciprocal vector, whose bands and matrix elements come from those of the nearest k-point (k·p) instead of from a calculation of their own; the states then go 1 Ry higher. How well these bands meet the eigenvalues of the neighbouring k-points is shown with the spectra."
            numeric
          />
        </>
      )}
    </>
  );
}
