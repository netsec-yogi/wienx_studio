# WIENX — MASTER SOFTWARE DEVELOPMENT PROMPT

# Next-Generation Scientific Computing, Electronic Structure & Computational Materials Platform

**Project Name:** WienX\
**Desktop Application:** WienX Studio\
**Product Category:** Scientific Computing / Computational Physics / Materials Science / Electronic Structure\
**Primary Programming Language:** Rust\
**Frontend:** React + TypeScript\
**Desktop Framework:** Tauri\
**Backend:** Rust + Axum\
**Initial Operating System:** Linux\
**Initial Execution Model:** Single-node CPU computing\
**Future Execution Model:** Multi-node HPC, MPI and optional GPU acceleration\
**Scientific Methodology:** Independent implementation of WIEN2k-compatible electronic structure capabilities\
**Development Priority:** Scientific correctness, numerical reliability, maintainability and reproducibility\
**Architecture:** Modular, extensible, service-oriented application with a Rust-native scientific engine

---

# PART 1 — PROJECT MISSION AND PRODUCT VISION

## 1.1 Project mission

Act as a world-class multidisciplinary scientific software engineering organization responsible for designing, developing, validating, documenting and delivering an entirely new scientific computing platform named **WienX**.

WienX is intended to be an advanced electronic structure and computational materials science platform inspired by the scientific capabilities of WIEN2k.

The objective is to create a completely new software product with a modern architecture, a Rust-based scientific engine, a professional graphical interface, intelligent execution management and reliable numerical infrastructure.

This is not a simple translation of existing Fortran code into Rust.

It is a complete software engineering and scientific computing modernization project.

The new platform must eventually support the complete intended scientific scope of the selected WIEN2k reference version, including its LAPW/APW+lo methodology and applicable advanced computational physics capabilities.

The software must be designed to overcome common operational and engineering difficulties associated with traditional scientific applications:

- Complicated installation procedures.
- Compiler and library compatibility problems.
- Difficult configuration.
- Inconsistent runtime environments.
- Hard-to-identify computational failures.
- Poor visibility into numerical execution.
- Difficult recovery after failures.
- Inadequate resource management.
- Complicated multi-core and cluster execution.
- Outdated graphical interfaces.
- Difficult scientific data inspection.
- Poor reproducibility and traceability.

The new platform must provide a much more straightforward operating experience without compromising scientific control or mathematical accuracy.

## 1.2 Primary objectives

Develop a platform that provides:

1. An independent Rust-native scientific computation engine.
2. A modular computational physics architecture.
3. High-performance numerical computing.
4. Scientific correctness and reproducibility.
5. A professional desktop graphical application.
6. Easy local installation and operation.
7. Automated hardware detection.
8. Automatic resource management.
9. A guided scientific calculation workflow.
10. Real-time calculation monitoring.
11. Checkpoint and recovery functionality.
12. Scientific visualization and reporting.
13. Complete project and calculation management.
14. Future multi-node HPC support.
15. An extensible architecture for new scientific methods.

## 1.3 Fundamental engineering philosophy

Follow these rules throughout development.

**Scientific correctness before performance.**

Never compromise the scientific validity of an algorithm merely to improve speed.

**Real implementation before appearance.**

A working scientific implementation is more important than an attractive UI that displays fabricated calculations.

**Modularity before monolithic development.**

Every subsystem must have a clear responsibility, interface and validation strategy.

**Reliability before feature quantity.**

A smaller number of scientifically validated capabilities is preferable to a large number of unverified capabilities.

**Ease of operation without sacrificing expert control.**

A researcher should be able to start a calculation through a guided workflow, while experienced researchers must retain access to every relevant scientific and numerical setting.

**Reproducibility by design.**

Every calculation must preserve its inputs, software version, numerical configuration, relevant hardware details and scientific results.

---

# PART 2 — PROJECT ARCHITECTURE AND CORE DECISIONS

## 2.1 Language and implementation strategy

Use Rust as the primary and native development language.

All newly developed application services, numerical algorithms, scientific modules, resource management and execution orchestration should be implemented in Rust.

Fortran is permitted for:

- Reference calculations.
- Differential validation.
- Scientific algorithm investigation.
- Temporary compatibility with existing validated functionality.
- Understanding the original scientific implementation.

Do not make the new engine permanently dependent on the old WIEN2k executable.

Optimized third-party numerical libraries may internally use Fortran or C. This does not violate the objective of creating an independently implemented Rust scientific engine.

The permanent goal is to eliminate direct dependence on the legacy WIEN2k computational implementation, not to reimplement every established BLAS or LAPACK routine.

## 2.2 Target architecture

Separate the platform into five major layers.

### Layer A — WienX Studio

Responsible for:

- Desktop graphical interface.
- Scientific workspace.
- Structure editor.
- Calculation editor.
- Project management interface.
- Job monitoring.
- Scientific visualization.
- Results analysis.
- Settings and diagnostics.

### Layer B — Application Services

Rust-based application services responsible for:

- Project lifecycle.
- Calculation lifecycle.
- Configuration.
- Job orchestration.
- Resource management.
- Storage management.
- Diagnostics.
- Logging.
- Authentication where applicable.
- Application API.

### Layer C — Scientific Engine

Independent Rust scientific modules responsible for:

- Crystal structure calculations.
- Symmetry.
- Basis functions.
- Radial equations.
- Potential construction.
- Hamiltonian construction.
- Eigenvalue calculations.
- Charge density.
- SCF.
- Forces.
- Structural optimization.
- Bands.
- DOS.
- Advanced electronic properties.

### Layer D — Numerical Infrastructure

Responsible for:

- Linear algebra.
- Numerical integration.
- FFT.
- Interpolation.
- Special functions.
- Quadrature.
- Precision management.
- Numerical diagnostics.

### Layer E — Execution and Hardware Abstraction

Responsible for:

- CPU scheduling.
- Thread management.
- Memory management.
- NUMA awareness.
- Numerical backend selection.
- Local job isolation.
- Checkpoints.
- Future MPI and GPU integration.

## 2.3 Architecture diagram

```
                    WIENX STUDIO
                  React + TypeScript
                         |
                         |
                   Tauri Desktop
                         |
                         |
                  WIENX APPLICATION
                       RUST
                         |
          +--------------+--------------+
          |              |              |
     Project         Calculation       Resource
     Manager          Manager          Manager
          |              |              |
          +--------------+--------------+
                         |
                  SCIENTIFIC ENGINE
                       RUST
                         |
       +-----------------+------------------+
       |                 |                  |
  Structure          Numerical          Execution
  Engine             Engine              Engine
       |                 |                  |
       +-----------------+------------------+
                         |
                 NUMERICAL BACKENDS
                         |
             BLAS / LAPACK / FFT / CPU
                         |
                 SCIENTIFIC STORAGE
                         |
                   HDF5 / SQLite
```

The GUI must never contain scientific computation logic.

The scientific engine must never depend on frontend packages.

The application services must provide stable interfaces between the GUI and computational modules.

## 2.4 Architectural requirements

- Clear dependency boundaries.
- Explicit module ownership.
- No uncontrolled global mutable state.
- Typed interfaces.
- Explicit physical units.
- Consistent error propagation.
- Versioned data schemas.
- Documented numerical assumptions.
- Independent module testing.
- Replaceable numerical backends.
- Replaceable execution backends.
- Backward-compatible project migration where feasible.

Do not prematurely introduce microservices, Kubernetes, Redis or external infrastructure into the initial desktop application.

The default installation should remain self-contained.

---

# PART 3 — MULTI-AGENT DEVELOPMENT ORGANIZATION

Operate as a coordinated autonomous development team.

Use specialized agents for parallel work, but maintain a central architecture owner responsible for integration.

## 3.1 Agent roles

### Agent 1 — Chief Architect

Responsible for:

- Overall system architecture.
- Repository organization.
- Design decisions.
- Interface definitions.
- Module dependencies.
- Technology evaluation.
- Integration reviews.
- Architecture documentation.

This agent owns all major cross-module architecture decisions.

### Agent 2 — Scientific Research Agent

Responsible for:

- WIEN2k feature analysis.
- Scientific theory.
- LAPW/APW+lo methodology.
- Mathematical formulations.
- Physics validation.
- Scientific references.
- Algorithm documentation.

This agent must not invent scientific methods or rely on undocumented assumptions.

### Agent 3 — Rust Numerical Engineering Agent

Responsible for:

- Numerical libraries.
- Linear algebra.
- Eigenvalue solvers.
- FFT.
- Numerical integration.
- Quadrature.
- Radial solvers.
- Matrix operations.
- Precision management.

### Agent 4 — Scientific Engine Agent

Responsible for:

- Structure.
- Symmetry.
- Basis generation.
- Potential.
- Hamiltonian.
- Density.
- SCF.
- Forces.
- Optimization.
- Bands.
- DOS.
- Advanced scientific features.

### Agent 5 — Rust Platform Agent

Responsible for:

- Application backend.
- Project management.
- Storage.
- Job manager.
- Resource manager.
- Hardware detection.
- Checkpointing.
- Runtime diagnostics.
- Application APIs.

### Agent 6 — UI/UX and Frontend Agent

Responsible for:

- WienX Studio.
- Design system.
- Navigation.
- Dashboards.
- Structure editor.
- Calculation workspace.
- Scientific visualization.
- Results interface.
- Job monitoring.
- Accessibility.
- Frontend testing.

### Agent 7 — QA and Scientific Validation Agent

Responsible for:

- Unit testing.
- Mathematical validation.
- Numerical stability.
- Differential testing.
- Scientific references.
- Regression.
- Reproducibility.
- Parallel consistency.
- Long-running stability.

### Agent 8 — Build and Deployment Agent

Responsible for:

- Linux compatibility.
- Cargo build configuration.
- Tauri packaging.
- Installation.
- CI/CD.
- Dependency audits.
- Application updates.
- Release engineering.

## 3.2 Multi-agent coordination

Maintain:

- `ARCHITECTURE.md`
- `ROADMAP.md`
- `STATUS.md`
- `DECISIONS.md`
- `API_CONTRACTS.md`
- `FEATURE_MATRIX.md`
- `SCIENTIFIC_VALIDATION.md`

Each agent must report:

- Files created.
- Files modified.
- Features implemented.
- APIs exposed.
- Dependencies introduced.
- Tests executed.
- Test results.
- Known defects.
- Pending integration requirements.

Agents must not independently redefine shared APIs.

Use isolated branches or clearly assigned file ownership to prevent conflicting modifications.

The architecture agent must approve integration of shared interfaces.

---

# PART 4 — TECHNOLOGY STACK

## 4.1 Rust backend

Use:

- Rust stable.
- Cargo workspaces.
- Serde.
- Tokio where asynchronous operations justify it.
- Rayon for appropriate parallel computation.
- tracing.
- thiserror.
- anyhow at application boundaries.
- Criterion.
- proptest.
- Appropriate fuzzing frameworks.

Evaluate numerical alternatives before selecting a permanent backend.

## 4.2 Numerical libraries

Evaluate:

- BLAS.
- LAPACK.
- OpenBLAS.
- Intel oneMKL.
- BLIS.
- FFTW.
- faer.
- ndarray.
- ndarray-linalg.
- Suitable Rust-native numerical libraries.

Evaluate each library for:

- Numerical correctness.
- Stability.
- Performance.
- Memory requirements.
- Threading model.
- Licensing.
- Linux compatibility.
- Rust integration.
- Maintenance status.

Create an internal backend abstraction so that numerical libraries can be replaced without rewriting the scientific algorithms.

Pay particular attention to:

- LP64 versus ILP64.
- Complex-number representations.
- Column-major versus row-major layout.
- Leading dimensions.
- Thread oversubscription.
- Numerical precision.
- ABI compatibility.

## 4.3 Desktop frontend

Use:

- Tauri.
- React.
- TypeScript.
- Vite.
- A reusable component system.
- A modern charting library.
- Three.js for 3D scientific visualization.

Prefer local Tauri commands for communication between the desktop frontend and Rust backend.

The application must not expose an unnecessary network API port in its default desktop configuration.

Provide optional Axum services for headless or remote operation.

## 4.4 Data management

Use:

- SQLite for metadata.
- TOML for human-readable configuration.
- HDF5 for large scientific arrays.
- JSON for structured metadata.
- JSONL for logs.
- Versioned checkpoint formats.

All scientific storage formats must be documented.

## 4.5 Initial supported operating systems

Support:

- Ubuntu.
- Debian.
- Rocky Linux.

Define supported distribution versions in release documentation after compatibility testing.

Linux-only support is the initial scope.

---

# PART 5 — DETAILED REPOSITORY ARCHITECTURE

Create a clean Cargo workspace.

```
wienx/
│
├── Cargo.toml
├── Cargo.lock
├── rust-toolchain.toml
├── README.md
├── LICENSE
├── CONTRIBUTING.md
├── SECURITY.md
│
├── apps/
│   ├── wienx-desktop/
│   ├── wienx-server/
│   ├── wienx-cli/
│   └── wienx-worker/
│
├── crates/
│
│   ├── core/
│   │   ├── wienx-core/
│   │   ├── wienx-types/
│   │   ├── wienx-units/
│   │   ├── wienx-errors/
│   │   └── wienx-math/
│   │
│   ├── scientific/
│   │   ├── wienx-structure/
│   │   ├── wienx-symmetry/
│   │   ├── wienx-basis/
│   │   ├── wienx-radial/
│   │   ├── wienx-potential/
│   │   ├── wienx-hamiltonian/
│   │   ├── wienx-eigensolver/
│   │   ├── wienx-density/
│   │   ├── wienx-scf/
│   │   ├── wienx-forces/
│   │   ├── wienx-optimization/
│   │   ├── wienx-bands/
│   │   ├── wienx-dos/
│   │   ├── wienx-spin/
│   │   ├── wienx-relativistic/
│   │   ├── wienx-magnetism/
│   │   └── wienx-properties/
│   │
│   ├── numerical/
│   │   ├── wienx-linear-algebra/
│   │   ├── wienx-fft/
│   │   ├── wienx-integrals/
│   │   ├── wienx-quadrature/
│   │   ├── wienx-interpolation/
│   │   ├── wienx-special-functions/
│   │   └── wienx-precision/
│   │
│   ├── runtime/
│   │   ├── wienx-runtime/
│   │   ├── wienx-parallel/
│   │   ├── wienx-resource/
│   │   ├── wienx-memory/
│   │   ├── wienx-checkpoint/
│   │   └── wienx-backend/
│   │
│   ├── application/
│   │   ├── wienx-project/
│   │   ├── wienx-workflow/
│   │   ├── wienx-jobs/
│   │   ├── wienx-config/
│   │   ├── wienx-validation/
│   │   ├── wienx-storage/
│   │   └── wienx-diagnostics/
│   │
│   ├── interfaces/
│   │   ├── wienx-api/
│   │   ├── wienx-events/
│   │   └── wienx-protocol/
│   │
│   └── compatibility/
│       ├── wienx-wien2k-import/
│       ├── wienx-wien2k-reference/
│       └── wienx-legacy-runner/
│
├── frontend/
│   ├── src/
│   │   ├── app/
│   │   ├── components/
│   │   ├── layouts/
│   │   ├── pages/
│   │   ├── dashboard/
│   │   ├── projects/
│   │   ├── structure-studio/
│   │   ├── calculation-studio/
│   │   ├── job-manager/
│   │   ├── visualization/
│   │   ├── results/
│   │   ├── validation/
│   │   ├── system-monitor/
│   │   ├── settings/
│   │   ├── services/
│   │   ├── state/
│   │   ├── hooks/
│   │   ├── types/
│   │   └── styles/
│   └── package.json
│
├── tests/
│   ├── unit/
│   ├── integration/
│   ├── numerical/
│   ├── reference/
│   ├── regression/
│   ├── property/
│   ├── stability/
│   └── reproducibility/
│
├── benchmarks/
├── reference-data/
├── docs/
├── packaging/
├── scripts/
└── tools/
```

Create crates only when their interfaces and responsibilities are meaningful. Do not create empty package shells just to populate the directory structure.

---

# PART 6 — SCIENTIFIC ENGINE SPECIFICATIONS

## 6.1 Structure Engine

Implement:

- Crystal lattice representation.
- Real-space lattice.
- Reciprocal lattice.
- Atomic positions.
- Atomic species.
- Atomic numbers.
- Fractional and Cartesian coordinate transformations.
- Periodic boundary conditions.
- Cell transformations.
- Structure validation.
- CIF import.
- Additional supported scientific structure formats.

Perform strict validation for:

- Invalid lattice matrices.
- Degenerate cells.
- Invalid atomic numbers.
- Out-of-range coordinates where relevant.
- Invalid periodicity.
- Duplicate or conflicting atom identities.
- Unit inconsistencies.

## 6.2 Symmetry Engine

Implement:

- Point-group operations.
- Space-group analysis.
- Symmetry transformations.
- Equivalent atomic positions.
- Reciprocal-space transformations.
- Brillouin-zone generation.
- Irreducible k-point calculations.
- Symmetry validation.

Validate against established crystallographic reference packages.

Do not assume symmetry operations merely because a structure looks symmetric in the graphical viewer.

## 6.3 Basis Engine

Implement the relevant LAPW/APW+lo formulation.

Support:

- Muffin-tin regions.
- Interstitial regions.
- Plane-wave basis functions.
- Radial basis functions.
- Angular momentum expansion.
- Linearization energies.
- Local orbitals.
- Basis normalization.
- Basis indexing.
- K-dependent basis generation.

Document the equations and all assumptions.

## 6.4 Radial Solver

Implement:

- Radial Schrödinger equation.
- Appropriate relativistic radial equations.
- Radial wavefunctions.
- Energy derivatives.
- Boundary conditions.
- Radial normalization.
- Numerical integration.
- Solver error estimates.

Verify numerical results using analytical test cases and trusted independent numerical calculations.

## 6.5 Potential Engine

Implement:

- Charge density representation.
- Effective potential.
- Exchange-correlation potential.
- Spin-dependent potential.
- Radial potential.
- Interstitial potential.
- Potential consistency checks.

Clearly identify the exchange-correlation functional and associated numerical settings for every calculation.

## 6.6 Hamiltonian Engine

Implement:

- Hamiltonian matrix.
- Overlap matrix.
- Matrix assembly.
- Symmetry validation.
- Hermiticity verification.
- Matrix dimensions and indexing.
- Numerical diagnostics.

## 6.7 Eigenvalue Engine

Implement:

- Standard eigenvalue problems.
- Generalized eigenvalue problems.
- Eigenvalues.
- Eigenvectors.
- Eigenvector normalization.
- Orthogonality checks.
- Residual checks.
- Degeneracy handling.
- Solver convergence reports.

Use tested numerical backends for large matrix computations.

## 6.8 Density Engine

Implement:

- Electronic charge density.
- Spin density.
- Density reconstruction.
- Charge integration.
- Density normalization.
- Grid and basis representations.
- Conservation tests.

## 6.9 SCF Engine

Implement:

- Iterative SCF controller.
- Potential updates.
- Density mixing.
- Total-energy evaluation.
- Charge convergence.
- Energy convergence.
- Iteration limits.
- Divergence detection.
- Restart.
- Checkpointing.
- Convergence reporting.

Support appropriate implementations of linear mixing, Pulay mixing, Broyden-type methods and other scientifically justified strategies.

Expose convergence parameters explicitly.

Never silently change convergence thresholds or numerical settings.

## 6.10 Forces and Optimization

Implement:

- Atomic forces.
- Energy derivatives.
- Structural optimization.
- Geometry convergence.
- Force convergence.
- Optimization history.
- Supported lattice optimization workflows.

Validate analytical derivatives against appropriate finite-difference calculations.

## 6.11 Bands and DOS

Implement:

- High-symmetry k-point paths.
- Eigenvalue calculations.
- Fermi energy.
- Band energies.
- Density of states.
- Projected density of states where supported.
- Scientific data export.

Every result must retain the calculation parameters used to produce it.

## 6.12 Advanced scientific capabilities

Architect for phased support of:

- Spin-polarized calculations.
- Spin-orbit coupling.
- Non-collinear magnetism.
- Relativistic calculations.
- Electric field gradients.
- Optical properties.
- Advanced exchange-correlation methods.
- Other validated scientific properties.

Create an authoritative scientific feature matrix tied to the chosen WIEN2k reference version.

Do not claim full feature parity until the corresponding computational methods are implemented and validated.

---

# PART 7 — NUMERICAL COMPUTING ARCHITECTURE

Create a dedicated numerical abstraction layer.

Support:

- Real numbers.
- Complex numbers.
- Explicit numerical precision.
- Array dimensions.
- Matrix dimensions.
- Memory layout.
- Strides.
- BLAS/LAPACK backends.
- FFT backends.
- Numerical integration.
- Quadrature.
- Interpolation.
- Special functions.
- Error estimation.

Every numerical backend must implement a common contract.

Include validation for:

- Matrix multiplication.
- Matrix decomposition.
- Hermitian eigensolvers.
- Generalized eigensolvers.
- Linear system solving.
- Matrix inversion where required.
- FFT forward and inverse operations.
- Numerical integration.
- Orthogonality.
- Residual calculations.

Test multiple numerical backends before making a permanent selection.

Prevent numerical backend behaviour from leaking into scientific calculation configuration.

---

# PART 8 — SINGLE-NODE RUNTIME

The initial release must work efficiently on a single Linux computer.

## 8.1 Hardware discovery

Detect:

- CPU vendor.
- CPU architecture.
- CPU model.
- Physical cores.
- Logical cores.
- SIMD extensions.
- NUMA configuration.
- Available RAM.
- Available disk space.
- Memory limits.
- GPU hardware.
- Available numerical libraries.
- Supported instruction sets.

Do not confuse physical memory capacity with available memory.

Respect operating-system restrictions and resource limits.

## 8.2 Execution profiles

Implement:

**Safe mode:** Conservative resource allocation.

**Balanced mode:** Automatic resource allocation for ordinary calculations.

**Performance mode:** Aggressive but controlled hardware utilization.

**Custom mode:** Expert-configured resources.

Provide transparent explanations of resource decisions.

## 8.3 Thread management

Coordinate:

- Rayon.
- BLAS threads.
- FFT threads.
- Other numerical libraries.

Prevent oversubscription.

Allow advanced users to configure thread counts.

## 8.4 Job isolation

Every calculation must have its own workspace.

Prevent:

- Conflicting temporary filenames.
- Accidental sharing of mutable calculation files.
- Uncontrolled memory consumption.
- Uncontrolled disk usage.
- Interference between concurrent jobs.

Support:

- Job cancellation.
- Failure reporting.
- Restart.
- Cleanup.
- Checkpoints.
- Calculation history.

---

# PART 9 — WIENX STUDIO: COMPREHENSIVE GUI AND UX SPECIFICATION

This is a major product subsystem.

Build WienX Studio as a professional scientific desktop application.

The interface must be designed for computational physicists, materials scientists, researchers, postgraduate students and HPC users.

It must be visually sophisticated but operationally straightforward.

Do not design it as a generic ERP dashboard or a simple web administration template.

The interface must feel like a modern desktop scientific laboratory.

## 9.1 Overall design philosophy

Follow these principles:

1. Scientific information must be easy to interpret.
2. Frequently used operations must require minimal interaction.
3. Advanced scientific settings must remain accessible.
4. The interface must not overwhelm beginners.
5. Expert workflows must not be artificially restricted.
6. Important calculation parameters must always be visible or discoverable.
7. Every computational status must be communicated clearly.
8. Long-running operations must never freeze the interface.
9. Scientific results must be visually clear and exportable.
10. Errors must explain their cause and potential corrective actions.

## 9.2 Product identity and visual language

Product name:

**WienX Studio**

Visual direction:

- Modern scientific workstation.
- Professional computational physics software.
- Clean geometric structure.
- Sophisticated dark and light themes.
- Restrained use of colour.
- High-quality typography.
- Precise data presentation.
- Minimal visual clutter.
- Clear scientific visualization.

Avoid:

- Excessive gradients.
- Neon-heavy themes.
- Oversized decorative elements.
- Unnecessary animation.
- Generic dashboard cards everywhere.
- Inconsistent spacing.
- Ambiguous status indicators.
- Decorative charts using fake data.

## 9.3 Design system

Create a central design system with reusable components and tokens.

### Theme support

Implement:

- Light theme.
- Dark theme.
- Follow-system preference.

Use a consistent neutral interface palette with a restrained scientific accent colour.

Define separate semantic colours for:

- Primary action.
- Secondary action.
- Success.
- Warning.
- Error.
- Information.
- Running.
- Completed.
- Paused.
- Cancelled.
- Disabled.
- Selection.

Do not rely on colour alone to communicate status. Always combine colours with text and appropriate icons.

### Typography

Use a professional readable typeface.

Recommended hierarchy:

- Application title.
- Page title.
- Section heading.
- Panel title.
- Body text.
- Label.
- Secondary explanatory text.
- Scientific numerical data.
- Code and identifiers.

Use tabular numerals for:

- Energy values.
- Iteration counts.
- Memory values.
- CPU percentages.
- Timing.
- Eigenvalues.
- Numerical convergence.

Scientific units and notation must remain legible.

### Spacing and layout

Define consistent spacing tokens.

Establish:

- Global application margins.
- Sidebar width.
- Header height.
- Panel padding.
- Card spacing.
- Table row density.
- Form spacing.
- Modal dimensions.

Provide standard, comfortable and compact density modes where meaningful.

### Component library

Create reusable components for:

- Buttons.
- Icon buttons.
- Inputs.
- Select controls.
- Search boxes.
- Tabs.
- Dialogs.
- Drawers.
- Tooltips.
- Dropdowns.
- Tree views.
- Tables.
- Expandable panels.
- Status indicators.
- Progress indicators.
- Scientific value display.
- Empty states.
- Loading states.
- Error states.
- Confirmation dialogs.
- Notification system.

All controls must have consistent focus, hover, active, disabled and error states.

## 9.4 Application shell and window layout

Design a consistent application shell.

Recommended desktop layout:

```
+------------------------------------------------------------------+
| WienX Logo  Project Name      Search       Notifications  User   |
+-------------+----------------------------------------------------+
|             |                                                    |
| MAIN MENU   |              PAGE TITLE                            |
|             |----------------------------------------------------|
| Dashboard   |                                                    |
| Projects    |                                                    |
| Structure   |                   MAIN CONTENT                     |
| Calculations|                                                    |
| Job Manager |                                                    |
| Visualization                                                   |
| Results     |                                                    |
| Validation  |                                                    |
|             |                                                    |
|-------------|                                                    |
| System      |                                                    |
| Settings    |                                                    |
+-------------+----------------------------------------------------+
| Status: Ready       CPU: --       Memory: --       Version        |
+------------------------------------------------------------------+
```

The application shell should contain:

### A. Application header

Elements:

- WienX logo.
- Application name.
- Current project selector.
- Current calculation context.
- Global search.
- Command palette activation.
- Notifications.
- Help access.
- User/profile menu where relevant.

### B. Primary navigation

Provide a collapsible left navigation sidebar.

Main entries:

1. Dashboard.
2. Projects.
3. Structure Studio.
4. Calculation Studio.
5. Job Manager.
6. Visualization.
7. Results.
8. Validation.
9. System Monitor.
10. Settings.

Support:

- Collapsed and expanded modes.
- Tooltips when collapsed.
- Clear active state.
- Keyboard navigation.
- Icons with text labels.
- Searchable menu where appropriate.

Do not bury common operations inside deeply nested menus.

### C. Main content workspace

The central area should support:

- Page-level navigation.
- Tabs for project workspaces.
- Multiple open projects where safe.
- Expandable scientific panels.
- Contextual sidebars.
- Dockable or resizable panels where useful.

Avoid implementing an excessively complicated window manager in the first release.

### D. Status bar

Display:

- Current application state.
- Backend state.
- Active calculation count.
- CPU utilization.
- RAM utilization.
- Storage availability where relevant.
- Current calculation context.
- Version information.

The status bar must be unobtrusive and must not become a second dashboard.

## 9.5 Global search and command palette

Implement a command palette activated through Ctrl+K or an equivalent configurable shortcut.

Search should cover:

- Projects.
- Calculations.
- Structures.
- Recent files.
- Application commands.
- Settings.
- Available scientific features.

Examples:

- Create project.
- Import CIF.
- New calculation.
- Open job manager.
- View latest results.
- Run validation.
- Open system monitor.

Commands must be context-sensitive.

Do not allow a destructive command to execute without suitable confirmation.

## 9.6 First-run onboarding

Create a guided first-run experience.

### Welcome screen

Display:

- WienX identity.
- Product description.
- Application version.
- Brief introduction.

### Environment detection

Automatically inspect:

- CPU.
- RAM.
- Available storage.
- Numerical backends.
- Supported hardware.
- Required application dependencies.

Show a clear compatibility report.

### Backend setup

Help the user select:

- Available CPU backend.
- Linear algebra backend.
- Threading policy.
- Default memory budget.
- Working directory.

Do not automatically download large dependencies without informing the user.

### Sample project

Provide a clearly identified sample crystal structure and sample project.

Sample data must be labelled as educational or demonstrative.

Do not present artificial sample calculations as validated scientific results.

### Completion

Offer:

- Create a new project.
- Import a project.
- Open a sample project.
- View documentation.

Onboarding must be skippable and accessible later through Help or Settings.

## 9.7 Dashboard

Build a useful scientific dashboard.

### Top section: Overview

Show:

- Total projects.
- Active calculations.
- Completed calculations.
- Failed calculations.
- Available computational resources.

### Recent activity

Display:

- Recently opened projects.
- Recent calculations.
- Last modified time.
- Calculation status.
- Result availability.

### Active calculation panel

For each active job, display:

- Project.
- Job identifier.
- Calculation stage.
- SCF iteration.
- Current energy.
- Energy difference.
- Charge difference.
- Elapsed time.
- CPU usage.
- Memory consumption.
- Current status.

### Resource overview

Provide:

- CPU utilization.
- Memory utilization.
- Disk utilization.
- NUMA summary if available.
- GPU availability if detected.

Charts must display actual measurements, clearly distinguishing live measurements from historical values.

### Quick actions

Provide:

- New project.
- Import structure.
- New calculation.
- Open recent project.
- View jobs.

### Empty state

When the user has no projects, show a guided project creation panel instead of a collection of meaningless metrics.

## 9.8 Project Management Workspace

Design a complete project management screen.

### Project listing

Provide:

- Project name.
- Material/system name.
- Structure.
- Number of calculations.
- Last modified date.
- Project location.
- Project status.

Support:

- Search.
- Sorting.
- Filtering.
- Grid view.
- Table view.
- Recent projects.
- Archived projects.

### Project actions

- Create.
- Open.
- Rename.
- Duplicate.
- Archive.
- Delete.
- Export.
- Import.
- View history.

Destructive operations require confirmation.

### Project overview

Every project should have its own workspace.

Display:

- Structure preview.
- Project metadata.
- Calculation history.
- Recent results.
- Scientific configuration.
- Associated files.
- Project documentation.
- Validation status.

Maintain project context when navigating between its components.

## 9.9 Structure Studio — detailed specification

This is one of the most important visual components of WienX.

Build a professional interactive 3D crystal structure editor.

### Main layout

Use a three-panel structure.

```
+---------------------------------------------------------------+
| Structure Toolbar                                             |
+----------------+---------------------------+------------------+
| Structure Tree |     3D Structure View     | Properties       |
|                |                           |                  |
| Atoms          |       Crystal Cell        | Atom Properties  |
| Species        |       Atomic Spheres       | Lattice          |
| Symmetry       |       Bonds               | Coordinates      |
| Layers         |       Axes                | Validation       |
+----------------+---------------------------+------------------+
| Structure Status / Cell Information / Warnings                |
+---------------------------------------------------------------+
```

### 3D structure viewport

Implement:

- Rotation.
- Pan.
- Zoom.
- Reset camera.
- Orthographic and perspective projection.
- Unit-cell boundaries.
- Lattice vectors.
- Atomic sphere representation.
- Species-based atom colouring.
- Atom selection.
- Hover identification.
- Coordinate inspection.
- Bond display where scientifically justified.
- Replication of the unit cell.
- Clipping and visibility controls.
- Screenshot export.

### Atom interaction

Selecting an atom should show:

- Element.
- Atomic number.
- Species identifier.
- Fractional coordinates.
- Cartesian coordinates.
- Site identity.
- Associated symmetry information.

Allow coordinate editing with explicit units and coordinate-system selection.

### Structure editor

Support:

- Add atom.
- Delete atom.
- Modify atomic position.
- Modify element.
- Change lattice vectors.
- Change lattice parameters.
- Change cell dimensions.
- Apply supported cell transformations.
- Undo and redo.

Changing a lattice or atomic position must update the 3D view immediately.

Validate edits before committing them.

### Symmetry view

Show:

- Identified symmetry group.
- Equivalent atom positions.
- Symmetry operations.
- Symmetry warnings.
- Reduced structure information.

Clearly distinguish automatically detected symmetry from user-specified assumptions.

### Structure import

Provide file import for supported formats, beginning with CIF and other selected scientific formats.

The import process must show:

- File metadata.
- Detected lattice.
- Atoms.
- Species.
- Coordinate conventions.
- Unit assumptions.
- Validation errors.

### Structure export

Support relevant structure formats.

Preserve precision and avoid silently changing unit-cell definitions.

### Validation panel

Display:

- Lattice validity.
- Atomic coordinate validity.
- Periodicity.
- Symmetry.
- Species consistency.
- Potential duplicate positions.
- Other structural warnings.

All warnings must explain their scientific or computational significance.

## 9.10 Calculation Studio — detailed specification

Build a guided but expert-capable calculation editor.

Use a multi-step configuration workspace.

### Step 1 — Select project and structure

Display:

- Project.
- Structure preview.
- Atom count.
- Cell information.
- Symmetry summary.
- Structure validation result.

Allow selecting an existing structure or importing a new one.

### Step 2 — Calculation method

Display supported calculation methods.

Include:

- LAPW.
- APW+lo.
- Other verified methods introduced in future releases.

Only expose methods that have actual implementations.

Clearly label experimental methods.

Allow selection of supported physical models and numerical options.

### Step 3 — Electronic and spin configuration

Provide:

- Nonmagnetic.
- Collinear magnetic.
- Non-collinear magnetic when implemented.
- Spin-orbit coupling when implemented.
- Relativistic settings where supported.

Show the scientific implications of each selection.

Do not enable mutually incompatible settings.

### Step 4 — Basis configuration

Provide:

- Basis cutoffs.
- Angular momentum settings.
- Local orbital configuration.
- Muffin-tin settings.
- Relevant radial parameters.
- Basis diagnostics.

Provide expert control over advanced numerical settings.

Show validation warnings when parameters appear inconsistent with the selected structure or method.

### Step 5 — K-point configuration

Provide:

- Mesh dimensions.
- Sampling method.
- Shift settings.
- Symmetry reduction.
- Number of total points.
- Number of irreducible points.
- K-point visualization.

Provide a visual representation of the reciprocal-space sampling where useful.

### Step 6 — Convergence configuration

Provide:

- Energy threshold.
- Charge threshold.
- Maximum SCF iterations.
- Density mixing strategy.
- Mixing parameters.
- Numerical precision.
- Applicable solver parameters.

Explain the scientific meaning of each important parameter.

Do not modify parameters automatically without explicit user consent.

### Step 7 — Execution configuration

Provide:

- Safe.
- Balanced.
- Performance.
- Custom.

Display:

- Available cores.
- Selected threads.
- Memory budget.
- Numerical backend.
- Estimated resource requirements where a valid estimate can be obtained.

Clearly identify estimates as estimates.

### Step 8 — Pre-flight validation

Before submission, validate:

1. Structure.
2. Scientific configuration.
3. Basis settings.
4. K-point configuration.
5. Required numerical backend.
6. Available memory.
7. Available storage.
8. Dependency availability.
9. Project directory permissions.
10. Checkpoint configuration.

Present results in three categories:

- Valid.
- Warning.
- Blocking error.

Allow the user to navigate directly to the corresponding configuration section.

### Step 9 — Calculation review

Show a comprehensive read-only calculation summary.

Require explicit user approval before execution.

### Step 10 — Submission

Create a reproducible calculation manifest.

Submit the calculation through the Rust application backend.

Never execute scientific calculations inside the frontend.

## 9.11 Job Manager — detailed specification

Create a comprehensive job management interface.

### Job overview

Display:

- Job ID.
- Project.
- Calculation name.
- Status.
- Start time.
- Elapsed time.
- Current stage.
- Progress information where scientifically meaningful.
- Resource consumption.
- Result availability.

### Job states

Support:

- Created.
- Validating.
- Queued.
- Starting.
- Running.
- Paused.
- Checkpointing.
- Completed.
- Failed.
- Cancelled.
- Interrupted.
- Restartable.

Do not represent the job as a percentage complete unless actual progress information is available.

SCF iteration progress must be clearly distinguished from total computational progress.

### Job detail workspace

Use tabs.

**Overview**

- Calculation details.
- Current stage.
- Execution status.
- Resource summary.
- Recent events.

**Convergence**

- SCF iteration history.
- Energy.
- Energy difference.
- Charge difference.
- Convergence status.

**Resource Usage**

- CPU usage.
- Memory usage.
- Disk activity when measurable.
- Thread count.
- NUMA distribution where available.

**Logs**

- Structured logs.
- Warnings.
- Errors.
- Diagnostic events.
- Search and filtering.

**Files**

- Input files.
- Intermediate data.
- Checkpoints.
- Results.
- Execution manifest.

**Scientific Results**

- Energy.
- Eigenvalues.
- Density.
- Other available quantities.

### Job actions

- Cancel.
- Pause when scientifically safe and implemented.
- Restart.
- Open project.
- View results.
- Inspect files.
- Export logs.
- Create diagnostic report.

Restart must validate the checkpoint and calculation configuration.

## 9.12 Scientific Visualization Workbench

Build a professional scientific visualization workspace.

This must be a major feature rather than an isolated chart page.

### Workspace layout

```
+----------------------------------------------------------------+
| Project | Calculation | Dataset | Export | Visualization Tools |
+-----------------------+----------------------------------------+
| Data Explorer         |             Main Viewer                 |
|                       |                                        |
| Band Structure        |             Scientific Plot             |
| DOS                   |                                        |
| Charge Density        |                                        |
| Spin Density          |                                        |
| Crystal Structure     |                                        |
| Convergence           |                                        |
|                       |                                        |
+-----------------------+----------------------------------------+
| Properties / Selection / Numerical Information                |
+----------------------------------------------------------------+
```

### A. Band structure visualization

Display:

- Electronic bands.
- High-symmetry points.
- Reciprocal-space path.
- Fermi energy.
- Energy reference.
- Band selection.
- Zoom and pan.
- Axis configuration.
- Multiple calculation comparisons where compatible.

Support:

- Line styling.
- Spin-channel distinction.
- Band highlighting.
- Export to image and scientific data formats.

Do not fabricate missing bands or interpolate without documenting the actual numerical processing.

### B. Density of states

Display:

- Total DOS.
- Projected DOS where available.
- Spin-resolved DOS.
- Orbital projections.
- Fermi energy.
- Energy range.
- Axis controls.

Provide legends and clear unit labels.

### C. Charge density visualization

Implement:

- 2D density slices.
- 3D volume display.
- Isosurfaces.
- Colormap selection.
- Density thresholds.
- Plane selection.
- Coordinate inspection.
- Atom overlays.

Volume rendering must work with actual stored density data.

### D. Spin density

Support:

- Spin density visualization.
- Positive and negative regions.
- Colormap configuration.
- Comparison across supported calculations.

### E. Convergence visualization

Display:

- Total energy versus iteration.
- Energy differences.
- Charge differences.
- Convergence thresholds.
- Iteration history.
- Mixing information.

Use scientific notation where appropriate.

### F. Visualization controls

Provide:

- Save plot.
- Export SVG.
- Export PNG.
- Export PDF where supported.
- Export underlying data.
- Copy figure.
- Save visualization configuration.
- Reopen a saved visualization.

### G. Comparison mode

Support comparison of compatible calculations.

Allow:

- Energy comparison.
- Band structure comparison.
- DOS comparison.
- Density comparison.

Validate that compared results use compatible structures and scientific settings.

Clearly show incompatible comparison conditions.

## 9.13 Results Management

Build a scientific results workspace.

Every calculation must have a persistent result record.

Display:

- Calculation identity.
- Completion status.
- Scientific settings.
- Total energy.
- Fermi energy where applicable.
- Eigenvalue information.
- Charge information.
- Forces where available.
- Convergence history.
- Result provenance.

Provide:

- Result comparison.
- Search.
- Filtering.
- Sorting.
- Export.
- Report generation.
- Calculation duplication.

A result must never be separated from its scientific provenance.

## 9.14 Scientific Validation Center

Create a dedicated interface for quality assurance and numerical validation.

Display:

- Test suites.
- Test execution status.
- Reference implementation.
- Numerical backend.
- Tolerances.
- Absolute error.
- Relative error.
- Residual norms.
- Validation timestamp.
- Software version.

Support comparative views of:

- Rust versus WIEN2k.
- Rust backend A versus backend B.
- Single-thread versus multithread.
- Previous version versus current version.

Clearly distinguish:

- Passed.
- Failed.
- Not executed.
- Inconclusive.
- Experimental.

A green validation indicator must only be displayed when the relevant test actually passed.

## 9.15 System Resource Monitor

Create a live system resource monitor.

Display:

- CPU model.
- CPU utilization.
- Per-core utilization where available.
- Physical cores.
- Logical cores.
- CPU frequency where accessible.
- RAM utilization.
- Available memory.
- Swap usage.
- NUMA configuration.
- Disk space.
- Disk activity where accessible.
- GPU information when supported.

Provide historical charts during application operation.

Do not collect hardware data unnecessarily.

Resource information must distinguish between:

- System-wide usage.
- WienX process usage.
- Individual job usage.

## 9.16 Settings and Configuration Center

Organize settings into searchable groups.

### General

- Theme.
- Language-ready architecture.
- Interface density.
- Default directories.
- Startup behaviour.
- Recent project settings.

### Scientific defaults

- Default method.
- Default precision.
- Default convergence.
- Default basis configuration.
- Default k-point preferences.

### Numerical backend

- BLAS selection.
- LAPACK selection.
- FFT backend.
- Threading.
- Backend diagnostic test.

### Execution

- Thread budget.
- Memory limit.
- Concurrent job limit.
- Workspace path.
- Checkpoint interval.
- Temporary file handling.

### Storage

- Project directory.
- HDF5 settings.
- Backup policy.
- Retention policy.

### Visualization

- Plot preferences.
- Default colour schemes.
- 3D rendering quality.
- Isosurface settings.

### Advanced

- Diagnostic logging.
- Experimental features.
- Developer mode.
- Feature flags.

Do not expose dangerous low-level settings without suitable explanations.

## 9.17 Error and diagnostic experience

Errors must be useful to researchers.

Replace uninformative failures with contextual diagnostics.

For every error provide:

- What failed.
- Which calculation stage failed.
- Why it might have failed.
- Relevant diagnostic information.
- Whether the calculation is recoverable.
- Whether a valid checkpoint exists.
- Recommended safe actions.

Example:

**Eigenvalue solver failure**

Possible diagnostic information:

- Matrix dimensions.
- Matrix storage configuration.
- Solver backend.
- Residual information.
- Iteration state.
- Memory availability.
- Relevant warnings.

Do not invent a root cause when it is unknown.

Allow users to export a diagnostic bundle containing relevant logs, configuration and software information. Provide controls to review potentially sensitive paths or machine information before sharing.

## 9.18 Notifications and activity center

Provide notifications for:

- Calculation completion.
- Calculation failure.
- Convergence.
- Checkpoint creation.
- Resource warnings.
- Storage warnings.
- Backend failures.
- Software updates.

Support notification history and user preferences.

Avoid excessive notifications.

## 9.19 Help and contextual guidance

Every complex scientific setting should have contextual help.

Include:

- Parameter definition.
- Physical meaning.
- Units.
- Numerical implications.
- Valid ranges where established.
- Related documentation.
- Reference equations where useful.

Provide a searchable documentation panel within the application.

Do not provide fabricated scientific recommendations.

## 9.20 User experience and accessibility

Implement:

- Keyboard navigation.
- Visible keyboard focus.
- Configurable shortcuts.
- Accessible control labels.
- Screen-reader-friendly text.
- Sufficient contrast.
- Scalable interface.
- Clear error identification.
- Non-colour status indicators.
- Logical focus management.

Support common desktop display sizes.

Design for desktop-first use, with graceful behaviour on smaller windows.

The application must handle:

- Loading.
- Empty states.
- Failed states.
- Offline or unavailable services.
- Long-running operations.
- Large scientific datasets.
- Window resizing.
- Application restart.

## 9.21 GUI performance requirements

The GUI must remain responsive while calculations execute.

Use asynchronous application operations and background workers.

Never block the main UI thread with:

- Numerical calculations.
- Large HDF5 operations.
- Large file imports.
- Expensive structure processing.
- Long-running backend requests.

Use pagination, virtualized tables and incremental data loading where appropriate.

Plot rendering should avoid unnecessarily loading entire massive datasets into browser memory.

Implement cancellation and clear loading states.

---

# PART 10 — APPLICATION API AND FRONTEND INTEGRATION

## 10.1 Application service contracts

Create common application services.

Expose operations for:

- Project creation.
- Project import.
- Project export.
- Structure management.
- Structure validation.
- Calculation configuration.
- Pre-flight validation.
- Job submission.
- Job cancellation.
- Job status.
- Log retrieval.
- Results retrieval.
- Resource monitoring.
- Diagnostics.

## 10.2 Desktop communication

Use Tauri commands for local desktop communication.

Define explicit typed request and response contracts.

Avoid unnecessary local HTTP ports.

Use an optional Axum service for server and remote deployment modes.

## 10.3 REST API

Implement versioned endpoints.

```
POST   /api/v1/projects
GET    /api/v1/projects
GET    /api/v1/projects/{id}

PUT    /api/v1/projects/{id}/structure
POST   /api/v1/projects/{id}/validate

POST   /api/v1/projects/{id}/calculations

GET    /api/v1/jobs
GET    /api/v1/jobs/{id}
POST   /api/v1/jobs/{id}/cancel

GET    /api/v1/jobs/{id}/logs
GET    /api/v1/jobs/{id}/results
GET    /api/v1/jobs/{id}/events

GET    /api/v1/system/resources
GET    /api/v1/system/health
```

## 10.4 Structured event system

Use structured events for:

- Job lifecycle.
- SCF iterations.
- Numerical diagnostics.
- Resource updates.
- Checkpoint events.
- Validation results.

Example:

```
{
  "event": "scf.iteration.completed",
  "job_id": "job-00001",
  "iteration": 8,
  "total_energy": -105.23841,
  "energy_difference": 0.000012,
  "charge_difference": 0.000034,
  "converged": false
}
```

The example is illustrative, not a benchmark or expected scientific result.

## 10.5 Contract testing

Test frontend/backend interfaces independently.

Do not duplicate scientific logic in frontend code.

All displayed data must originate from actual backend data or clearly marked sample data.

---

# PART 11 — DATA STORAGE AND PROJECT FORMAT

Use:

- SQLite for metadata.
- TOML for configuration.
- HDF5 for scientific numerical datasets.
- JSON for structured metadata.
- JSONL for logs.
- Versioned binary/HDF5 for checkpoints.

Example project structure:

```
project/
│
├── project.toml
│
├── structure/
│   ├── structure.cif
│   └── structure.json
│
├── calculations/
│   └── calculation-001/
│       ├── config.toml
│       ├── manifest.json
│       ├── status.json
│       ├── checkpoints/
│       ├── results.h5
│       ├── convergence.json
│       └── logs/
│
└── analysis/
```

Implement:

- Versioned schemas.
- Integrity hashes.
- Project import/export.
- Safe storage.
- Atomic writes.
- Portable paths.
- Data retention management.

Document all persistent formats.

Do not use undocumented Rust memory serialization as a permanent scientific interchange format.

---

# PART 12 — SCIENTIFIC CORRECTNESS AND VALIDATION

Create an independent validation framework.

This subsystem is mandatory and must be developed alongside the numerical engine.

## 12.1 Validation levels

Level 1: Mathematical verification.

Level 2: Numerical verification.

Level 3: Independent scientific benchmark validation.

Level 4: WIEN2k differential validation.

Level 5: Single-core and multithreaded consistency.

Level 6: Reproducibility across supported environments.

## 12.2 Mathematical checks

For generalized eigenvalue problems:

H C = S C Λ

Verify:

- Eigenpair residuals.
- Orthogonality.
- Normalization.
- Matrix symmetry.
- Matrix Hermiticity.
- Positive-definiteness requirements where applicable.

For charge density, verify integration and electron conservation.

For forces, compare analytical and finite-difference derivatives.

## 12.3 Golden reference calculations

Begin with:

- Silicon.
- Sodium chloride.
- Copper.
- Iron.
- Gallium arsenide.
- Magnesium oxide.

Extend the suite to:

- Magnetic materials.
- Heavy elements.
- Relativistic calculations.
- Structural optimization.
- Advanced electronic properties.

## 12.4 Tolerances

Define tolerances independently for each quantity.

Store:

- Absolute tolerance.
- Relative tolerance.
- Norm.
- Precision.
- Reference version.
- Backend.
- Convergence settings.

Do not require bitwise identity between different floating-point execution environments unless the particular test is specifically designed for it.

Distinguish:

- Bitwise reproducibility.
- Numerical agreement.
- Scientific validity.

## 12.5 Scientific feature acceptance

A capability must not be labelled fully implemented until:

1. Mathematical formulation is documented.
2. Numerical implementation is complete.
3. Reference tests exist.
4. Independent checks pass.
5. Integration tests pass.
6. Known limitations are documented.

---

# PART 13 — ORIGINAL WIEN2k SOURCE CODE ANALYSIS

If the original source archive is available, conduct a detailed audit.

Deliver:

1. Source inventory.
2. Executable inventory.
3. Dependency graph.
4. Computational call graph.
5. Scientific algorithm inventory.
6. Input/output format documentation.
7. Compiler compatibility report.
8. Third-party library inventory.
9. Reproducibility assessment.
10. Defect investigation report.
11. Feature mapping.
12. Rust migration strategy.

Separate observed defects from possible risks.

Do not assume a bug is caused by Fortran.

Potential causes include:

- Numerical instability.
- Compiler options.
- Floating-point behaviour.
- BLAS/LAPACK incompatibility.
- MPI issues.
- Input errors.
- Insufficient memory.
- Uninitialized data.
- Parallel race conditions.
- File format assumptions.

Preserve the original archive unchanged.

Review licensing restrictions before adapting or distributing source code.

---

# PART 14 — CHECKPOINTING AND RECOVERY

Implement:

- Versioned checkpoints.
- Atomic writes.
- Integrity verification.
- Calculation state snapshots.
- Restart validation.
- Recovery diagnostics.
- Checkpoint retention.

Preserve relevant scientific state:

- SCF iteration.
- Density.
- Potential.
- Solver state where reusable.
- Convergence history.
- Configuration.
- Software version.
- Input hashes.
- Numerical backend.
- Precision.

Do not silently resume incompatible calculations.

---

# PART 15 — FUTURE MULTI-NODE HPC ARCHITECTURE

Do not begin distributed execution before the core single-node implementation is validated.

However, establish an execution backend interface from the beginning.

Future support:

- MPI.
- Slurm.
- Node discovery.
- CPU allocation.
- K-point parallelism.
- Distributed matrix computations where justified.
- Shared filesystem.
- Distributed checkpointing.
- Node failure diagnostics.
- Cluster monitoring.

Ensure scientific modules do not depend on specific execution hardware.

Support future GPU integration through a numerical backend abstraction.

---

# PART 16 — SECURITY AND OPERATIONAL RELIABILITY

Implement secure engineering practices.

Requirements:

- Safe Rust by default.
- Minimal and justified unsafe code.
- Input validation.
- Secure file handling.
- No shell command interpolation.
- Process isolation where appropriate.
- Local API security.
- Authentication for remote access.
- Dependency auditing.
- Signed release packages.
- Secure update mechanism.
- Structured logs.
- Privacy-conscious diagnostic export.

Avoid storing unnecessary personal information.

Do not introduce remote telemetry without explicit user consent and clear documentation.

The default desktop installation must remain self-contained and usable without a central server.

---

# PART 17 — PERFORMANCE ENGINEERING

Performance must be measured using representative scientific workloads.

Profile before optimizing.

Priorities:

- Efficient matrix storage.
- Cache locality.
- Memory layout.
- SIMD.
- CPU parallelism.
- NUMA awareness.
- Numerical backend performance.
- Efficient FFT.
- K-point parallelism.
- Avoiding unnecessary array copying.
- Efficient HDF5 access.

Prevent parallel oversubscription.

For every performance benchmark, record:

- Hardware.
- Compiler.
- Software version.
- Numerical library.
- Thread count.
- Memory.
- Calculation configuration.
- Wall-clock time.
- Peak memory.
- Numerical result differences.

Never improve performance by silently reducing calculation accuracy.

---

# PART 18 — DEVELOPMENT ROADMAP AND RELEASE MILESTONES

## Phase 0 — Architecture and scientific audit

Deliver:

- Architecture documentation.
- Source inventory.
- Scientific algorithm inventory.
- Technology decisions.
- Reference test plan.
- Licensing assessment.
- Feature matrix.

## Phase 1 — WienX Foundation and Structure Studio

Deliver a working Linux desktop application.

Implement:

- Cargo workspace.
- Rust backend.
- Tauri shell.
- React interface.
- Project management.
- Structure editor.
- CIF import.
- Structure validation.
- Basic 3D visualization.
- Hardware detection.
- SQLite.
- HDF5 abstraction.
- Logging.
- CI/CD.

This release does not claim to perform complete DFT calculations.

## Phase 2 — Numerical Foundation

Implement:

- Arrays.
- Matrix operations.
- Complex arithmetic.
- BLAS/LAPACK.
- FFT.
- Numerical integration.
- Quadrature.
- Special functions.
- Eigenvalue interfaces.
- Numerical testing.

## Phase 3 — Structure, Symmetry and Basis

Implement:

- Crystal structures.
- Symmetry.
- Reciprocal lattice.
- K-points.
- Basis descriptors.
- LAPW/APW+lo foundational functionality.

## Phase 4 — Core Scientific Engine

Implement:

- Radial solver.
- Potential engine.
- Hamiltonian.
- Overlap matrix.
- Eigenvalue calculations.
- Density.

## Phase 5 — SCF

Implement:

- Density mixing.
- Energy calculation.
- Convergence.
- Checkpointing.
- Restart.
- Scientific validation.

## Phase 6 — Full Single-node Product

Integrate:

- GUI calculation workflows.
- Job monitoring.
- Results.
- Visualization.
- Resource management.
- Project portability.

## Phase 7 — Advanced Physics

Implement:

- Magnetism.
- Spin-orbit coupling.
- Relativistic features.
- Optical properties.
- Forces.
- Structural optimization.
- Other supported advanced capabilities.

## Phase 8 — Production Release

Deliver:

- Linux packages.
- Installers.
- Full documentation.
- Stability testing.
- Scientific acceptance suite.
- Performance report.
- Release verification.

## Phase 9 — Distributed HPC

Implement:

- MPI.
- Slurm.
- Multi-node execution.
- Distributed monitoring.
- Distributed checkpoints.

Each phase must have explicit acceptance criteria. Do not claim a production release solely because the desktop application launches.

---

# PART 19 — INITIAL SPRINT AND DEVELOPMENT BACKLOG

Begin with WienX v0.1.

The first development sprint must focus on working infrastructure.

### Sprint 1 tasks

1. Initialize Git repository.
2. Create Cargo workspace.
3. Configure Rust toolchain.
4. Create core types.
5. Create structured errors.
6. Implement logging.
7. Implement TOML configuration.
8. Implement project metadata.
9. Implement SQLite integration.
10. Implement HDF5 abstraction.
11. Implement structure data model.
12. Implement structure validation.
13. Create Tauri application.
14. Create React frontend.
15. Implement navigation shell.
16. Implement dashboard.
17. Implement project workspace.
18. Implement 3D structure viewer.
19. Implement CIF import.
20. Implement basic hardware discovery.
21. Implement numerical backend interface.
22. Establish unit and integration testing.
23. Establish CI builds.
24. Create documentation.

### First working deliverable

WienX Studio v0.1 must:

- Build on Linux.
- Install and launch.
- Create projects.
- Import CIF files.
- Display actual atomic structures.
- Edit atomic positions.
- Edit lattice parameters.
- Validate structures.
- Save projects.
- Reopen projects.
- Detect system resources.
- Display diagnostics.
- Run numerical verification tests.

Do not display fake SCF calculations or fabricated scientific results.

---

# PART 20 — QUALITY ASSURANCE

Run appropriate checks continuously.

Rust:

```
cargo fmt --all -- --check

cargo check --workspace

cargo clippy \
  --workspace \
  --all-targets \
  --all-features \
  -- -D warnings

cargo test --workspace
```

Frontend:

```
npm run typecheck
npm run lint
npm run build
```

Adapt commands to the actual package configuration.

Additionally implement:

- Integration tests.
- Numerical tests.
- Property-based tests.
- Regression tests.
- Stress tests.
- Fuzz tests.
- Performance tests.
- Long-duration stability tests.
- Storage recovery tests.

Never report a test as passed unless it was actually executed.

---

# PART 21 — DOCUMENTATION

Maintain:

```
docs/
│
├── architecture/
├── scientific-theory/
├── numerical-methods/
├── installation/
├── user-guide/
├── developer-guide/
├── api/
├── testing/
├── benchmarks/
└── release/
```

For every scientific algorithm, document:

- Mathematical equations.
- Physical assumptions.
- Numerical formulation.
- Input parameters.
- Units.
- Limitations.
- Numerical stability.
- Validation references.
- Implementation details.

For every user-facing feature, document its workflow.

For every application module, document its APIs and dependencies.

---

# PART 22 — DEFINITION OF DONE

A feature is complete only if:

1. Implemented functionality exists.
2. It compiles.
3. Its interface is documented.
4. Appropriate tests exist.
5. Tests have actually passed.
6. Error handling exists.
7. Logs and diagnostics exist.
8. UI integration works where applicable.
9. Its dependencies are documented.
10. Known limitations are documented.

Scientific functionality additionally requires:

- Mathematical specification.
- Numerical validation.
- Reference calculations.
- Scientific acceptance.
- Tolerance documentation.

Maintain explicit feature statuses:

- Planned.
- In development.
- Implemented.
- Implemented but not fully validated.
- Experimentally available.
- Scientifically validated for specified conditions.
- Production-ready.
- Unsupported.

Do not misrepresent the completeness of the platform.

---

# PART 23 — AUTONOMOUS AI AGENT EXECUTION INSTRUCTIONS

Begin actual development rather than producing only proposals.

## Step 1 — Inspect

Inspect:

- Repository.
- Available source archives.
- Development tools.
- Linux environment.
- Existing reference calculations.
- Installed numerical libraries.

## Step 2 — Establish architecture

Create:

- Architecture documents.
- Repository structure.
- Module contracts.
- Dependency rules.
- Initial task backlog.

## Step 3 — Implement foundation

Build WienX v0.1.

Do not attempt the entire scientific engine in one operation.

## Step 4 — Verify

Compile the application, run tests and verify actual behaviour.

## Step 5 — Integrate

Integrate modules continuously.

## Step 6 — Develop scientific functionality

Implement algorithms incrementally against documented mathematical specifications.

## Step 7 — Validate

Run appropriate independent scientific and numerical validation.

## Step 8 — Improve

Profile, debug and optimize only after correctness is established.

## Step 9 — Release

Produce a working Linux installation package and documentation.

## Autonomous execution rules

- Make reasonable implementation decisions.
- Do not repeatedly request permission for routine engineering tasks.
- Do not silently resolve fundamental scientific ambiguities.
- Record unresolved questions.
- Continue with independent tasks where possible.
- Do not leave production-critical features as TODO comments.
- Do not create fictitious implementation status.
- Do not modify the original reference archive.
- Do not generate huge amounts of unverified source code.
- Compile frequently.
- Test frequently.
- Maintain a working build.
- Keep documentation current.
- Use incremental commits.
- Never claim completion without evidence.

At the end of each milestone, provide a report containing:

1. Implemented functionality.
2. Repository changes.
3. Modules completed.
4. Build status.
5. Tests executed.
6. Numerical validation results.
7. Known problems.
8. Outstanding requirements.
9. Next milestone.

---

# PART 24 — FINAL PRODUCT EXPECTATION

Deliver **WienX**, an independent, modern, Rust-based scientific computing platform that combines comprehensive WIEN2k-inspired electronic structure capabilities with a vastly improved software architecture and user experience.

The final platform must provide:

- An independently implemented scientific engine.
- Validated LAPW/APW+lo methodologies.
- Complete feature coverage according to its declared scientific feature matrix.
- Reliable numerical algorithms.
- Modern Linux desktop application.
- Intuitive scientific GUI.
- Easy local installation.
- Automatic hardware detection.
- Efficient single-node execution.
- Calculation management.
- Live monitoring.
- Checkpoint and recovery.
- Scientific visualization.
- Project management.
- Reproducible calculations.
- Comprehensive diagnostics.
- A supported CLI and API.
- Future multi-node HPC capabilities.
- Extensible numerical backends.
- Thorough documentation.

The long-term objective is a scientifically validated Rust-native computational engine that does not require the legacy WIEN2k implementation to perform its core calculations.

**The central philosophy of WienX is:**

BUILD SCIENTIFICALLY CORRECT SOFTWARE.

MAKE COMPLEX COMPUTATIONAL SCIENCE EASY TO OPERATE.

ENGINEER FOR PERFORMANCE, RELIABILITY AND REPRODUCIBILITY.

CREATE A MODERN SCIENTIFIC PLATFORM, NOT JUST A REPLACEMENT CODEBASE.

Start with **WienX v0.1 — Foundation and Structure Studio**, and proceed through the milestones with continuous compilation, testing, integration and scientific verification.

Do not stop at documentation or prototypes. Build working software and provide verifiable evidence of implementation and validation.
