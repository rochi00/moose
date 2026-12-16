# Paper-resolution shrinkage Stefan validation (h-primary low-Mach enthalpy method)

Date: 2026-08-14
Branch: `solidification`
Commit: `70f1b92c03` ("Add fully conservative h-primary low-Mach enthalpy method")
Working tree: clean at time of run.

## Case

One-dimensional two-phase variable-density (shrinkage) Stefan problem at the
published paper resolution: an initially liquid aluminum-like PCM solidifies
from a cold wall, with rho_solid/rho_liquid = 2700/500 = 5.4 so the density
jump at the front pulls liquid toward the wall through the far-field outflow
boundary.

Reference: exact similarity solution of the variable-density Stefan problem
(`stefan_reference.py`, case `shrinkage`), interfacial energy balance solved
for lambda with the density-ratio advection shift z_l = lambda*rho_s/rho_l.

## Run configuration

Input: `variable_density_stefan.i` (this directory), executed from this
directory with:

```
../../../../../navier_stokes-opt -i variable_density_stefan.i \
  Nx=1280 length=1 rho_solid=2700 rho_liquid=500 \
  time_step=1e-4 end_time=10 Executioner/num_steps=100000 \
  Outputs/checkpoint=false Outputs/file_base=shrinkage_paper
```

- Nx = 1280, length = 1 m (h = 7.8125e-4 m), dt = 1e-4 s, end time 10 s
  (100,000 backward-Euler steps for mass/enthalpy; BDF2 momentum/pressure).
- Startup interface CFL ~ 0.36 (regression suite uses ~ 0.45).
- h-primary mode: `low_mach_solve_for_enthalpy = true`,
  `low_mach_synchronize_density_to_eos = false`, `eos_feedback_steps = 10`.
- Serial execution (measured 6.5x faster per step than 4 MPI ranks for this
  1D problem); wall time ~ 65 minutes.

Reproduction caveats (both hit during this study):

1. `Outputs/checkpoint=false` is required: MOOSE's auto-created wall-time
   checkpoint (fires at 3600 s) segfaults in `dataStore<NumericVector>` while
   serializing a stale restartable PETSc vector (pre-existing latent bug on
   this branch, crash report navier_stokes-opt-2026-08-13-191342.ips).
2. `Executioner/num_steps=100000` is required: letting the run hit
   `end_time` exactly triggers a round-off sliver step (dt ~ 1e-11) whose
   1/dt scaling produces a NaN linear-solver tolerance and aborts before the
   FINAL-time CSV output executes.

## Results at t = 10

| Quantity                   | Numerical      | Analytical      | Error          | Regression tol |
| -------------------------- | -------------- | --------------- | -------------- | -------------- |
| Interface position [m]     | 0.0405197      | 0.0407668       | 0.61% rel      | 8%             |
| Temperature RMSE (norm.)   | 3.63e-4        | erf/erfc        | 3.63e-4        | 7.5e-3         |
| Bulk liquid velocity [m/s] | (profile)      | -0.0089687      | 2.85e-3 abs    | 0.1            |
| lambda (reference)         | -              | 0.487818        | -              | -              |
| Mass closure over 10 s     | -3.34e-9 abs   | 0               | 3.8e-11 rel    | round-off      |

Validation command:

```
python3 validate_stefan.py --case shrinkage --time 10 \
  --file-base shrinkage_paper \
  --interface-relative-tolerance 0.08 \
  --temperature-rmse-tolerance 0.0075 \
  --velocity-absolute-tolerance 0.1 \
  --velocity-interface-buffer-cells 15
```

Mass closure = mass_change + accumulated_boundary_outflow * dt from
`shrinkage_paper.csv` (backward-Euler-consistent accumulation): total mass
change +89.039213674578 balanced by the time-integrated published boundary
mass flux to -3.3410e-9 absolute after 100,000 steps (pure round-off
accumulation, ~ sqrt(N)*eps growth; no systematic drift).

Determinism check: an earlier identical run that crashed on the sliver step
after completing step 100,000 logged the same closure digit-for-digit
(-3.3410145761e-9).

## Convergence context (same commit)

| Configuration              | Interface rel. error | T RMSE (norm.) |
| -------------------------- | -------------------- | -------------- |
| Nx=320,  dt=1e-6,  t=0.01  | 2.03%                | 6.5e-4         |
| Nx=640,  dt=5e-7,  t=0.01  | 0.73%                | 5.6e-4         |
| Nx=640,  dt=2.5e-7, t=0.01 | 0.72%                | 5.6e-4         |
| Nx=1280, dt=1e-4,  t=10    | 0.61%                | 3.6e-4         |

The pre-fix baseline (end-of-step EOS density sync) anti-converged on this
case: +3.4% at Nx=320 growing to +9.2% at Nx=640, because the sync teleported
mass/energy at the front each step. The h-primary method converges under
refinement and the error does not accumulate over the 1000x longer paper
horizon.

## Source files (method implementation, commit 70f1b92c03)

- `modules/navier_stokes/src/executioners/ReducedPressurePIMPLESolve.C` (+.h)
  h-primary Picard branch (`low_mach_solve_for_enthalpy`), EOS-sync guard
  (`low_mach_synchronize_density_to_eos`), h-mode operator validation.
- `modules/navier_stokes/src/linearfvkernels/LinearFVEnthalpyConduction.C` (+.h)
  NEW deferred-correction conduction kernel: implicit k*dT/dh matrix on h,
  RHS correction to the exact two-point k*grad(T) flux (zero away from the
  mushy front).
- `modules/navier_stokes/src/functormaterials/LowMachEnthalpyThermodynamicsFunctorMaterial.C` (+.h)
  enthalpy-input mode (`specific_enthalpy` parameter), new `low_mach_k_dT_dh`
  functor.
- `modules/navier_stokes/src/userobjects/LowMachDivergenceSource.C` (+.h)
  advected-density history in the heating-rate reconstruction; integral EOS
  feedback (`eos_feedback_steps`) driving rho_adv -> rho_eos through the
  implicit pressure path.
- `modules/navier_stokes/src/linearfvkernels/LinearFVLowMachEnthalpyAdvection.C`
  reused unchanged (`variable = h`, `specific_enthalpy = h`, `dh_dT = 1`
  reduce CUI to pure-h form).
- `framework/src/linearfvkernels/LinearFVTimeDerivative.C`
  reused unchanged (`factor = rho_adv`, `use_old_state_factor_for_rhs = true`
  gives the exact conservative d(rho*h)/dt).
- `modules/navier_stokes/test/tests/finite_volume/solidification/low_mach_enthalpy/variable_density_stefan.i`
  h-primary input (this case), including the mass-closure postprocessors.
- `modules/navier_stokes/test/tests/finite_volume/solidification/low_mach_enthalpy/stefan_reference.py`
  and `validate_stefan.py`: analytical reference and comparison tooling.

## Data files (this directory)

- `shrinkage_paper.csv` - scalar time series (total mass, mass change,
  boundary flux, accumulated flux, mass closure, max velocity).
- `shrinkage_paper_temperature_profile_*.csv` - T(x) at t = 10.
- `shrinkage_paper_liquid_fraction_profile_*.csv` - phi(x) at t = 10.
- `shrinkage_paper_velocity_profile_*.csv` - vel_x(x) at t = 10.
- `shrinkage_paper.log` / `shrinkage_paper_crashed.log` - full console logs
  (per-step postprocessor tables; large, safe to delete once archived).
