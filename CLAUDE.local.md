# Session Memory: CLSVOF + AMR development (branch `single_phase_vof`)

Last updated: 2026-08-11. Status snapshot of the geometric CLSVOF / PLIC / AMR work
in `modules/navier_stokes`. Base branch for PRs: `next`.

## Environment
- Conda env: `moose-dev=2026.06.07` (mpich). Activate via `source ~/.zshrc` first (conda not on default PATH).
- Mac SDK: `MacOSX15.5.sdk` symlinked into `~/sdks/`.
- Executable: `modules/navier_stokes/navier_stokes-opt`.
- clangd diagnostics are unreliable (no include paths); the compiler is the arbiter.

## Completed and validated

### 1. Second-order L-inf convergence under AMR (DONE)
- `ComputeLinearFVLimitedGradientThread`: epsilon-regularized Venkatakrishnan limiter
  (eps^2 = (K*h)^3, K=5), replacing the hard `admissible_delta <= 0 -> alpha = 0` clip.
- Added Michalak--Ollivier-Gooch (MOG) limiter as a *separate option* (user explicitly
  said do NOT replace Venkat): cubic plateau P(y)=y-(4/27)y^3, y_t=1.5, smooth-extremum
  sigma switch with (kappa*h)^3 threshold (kappa=5), extended vertex-neighbor bounds via
  `nodeToActiveSemilocalElemMap`. Needed `ElementPointNeighborLayers` RM (layers=1) in
  `LinearFVMaterialAdvection` for MPI ghosting (segfaulted without it).
- `GradientLimiterType.h`: added `MichalakOllivierGooch = 1`.
- `LinearFVMaterialAdvection`: `muscl_gradient_limiter` MooseEnum (`venkatakrishnan mog`).
- Convergence results: uniform L-inf order 1.46 -> 2.61 with eps-fix; AMR band-edge
  3.5e-3 floor was limiter-independent; the real fix was **buffered tagging**
  (refine band leading the interface, AMReX n_error_buf concept) -> AMR L-inf p = 2.02.
- MOG test suite: 44/47; the 3 "failures" are WY-exactness regolds (see below).

### 2. PLIC/CLSVOF robustness (DONE, user-driven: "make PLIC more robust")
Root causes were scale-dependent absolute tolerances and the unbounded EI-EA split:
- `PLICGeometry.C` isConvex: cross-product test now relative to edge norms.
- `MassConservedLevelSetCorrector.C`: polygonArea checks relative to hmax^2 (2 sites).
- `CLSVOFTransport.{h,C}`: added `weymouthYueUpdate` (Weymouth-Yue JCP 2010 bounded
  dilatation form, indicator c = H(alpha_old - 1/2)); alpha uses WY, phi keeps
  `splitScalarUpdate`.
- `ConservativeGeometricCLSVOFAdvector`: `_dilatation_indicator` FluxMap frozen before
  sweeps; sliver-flux cutoff now relative (64*eps*min bbox extent); the CFL-1/2 hard
  guard now only fires on *interfacial* faces (alpha in (1e-8, 1-1e-8) either side).
- `RhieChowMassFlux::maxCourant`: `volume <= libMesh::TOLERANCE` silently skipped ALL
  level-2 AMR cells (V~5e-7 m^2); now a positivity/finite guard only.
- WY makes inflow/outflow conservation *exact* (phase_area_change 5.000000e-4 vs old
  EI-distorted 4.995005e-4 gold) -- regolds justified, awaiting user sign-off:
  - `geometric_clsvof_inflow` / `geometric_clsvof_outflow` golds
  - `amr_smooth_pulse` family (eps-limiter accuracy improved; conservation bit-identical)

## Active task: dam-break CLSVOF+AMR run to t=0.2 (BLOCKED on user decision)

Input: `/Users/rochishnuchowdhury/Work/INL/moose/dam_break_openfoam_geometry_clsvof_amr.i`
(repo root; CLSVOF+AMR twin of the MULES `dam_break_openfoam_geometry.i`; OpenFOAM
damBreak_MM_a2250 geometry, a=0.05715, base 200x25, quarter-cell interface offset because
the box edge coincides with faces, WY + vof_boundedness_tolerance=1e-6, venkat MUSCL for
phi, `SharpInterfaceCourantDT` max_courant=0.25, max_dt=1e-4).

Run command (2 AMR levels, from repo root):
```
./modules/navier_stokes/navier_stokes-opt -i dam_break_openfoam_geometry_clsvof_amr.i \
  amr_levels=2 Outputs/file_base=dam_break_clsvof_amr2 > dam_break_clsvof_amr2.log 2>&1
```

History of attempts, each abort root-caused and fixed:
step 3 (no interfacial cells -> interface offset), 12/66 (convexity/area abs tolerances),
80 (WY <5e-7 overshoot -> 1e-6 clamp), 105 (gas-jet CFL false positive -> interfacial-only
guard), 146/448 (maxCourant skipping level-2 cells), 614 (gas jet throttling global
Courant metric -> maxAlphaCo mask), 673 x2 (orphaned-wisp PLIC failures -> fallbacks).

**Fix 8 (implemented, user-approved): interface-masked Courant metric (OpenFOAM
maxAlphaCo pattern).** `RhieChowMassFlux::maxCourant(dt, interface_fraction=nullptr,
interface_band=0.01)` optional args skip cells with alpha outside (0.01, 0.99);
`SharpInterfaceCourantDT` gained `interface_fraction`/`interface_fraction_band` params;
input sets `interface_fraction = 'alpha'`. Result: run passed old t=0.0363 stall.

**Fix 9 (implemented): orphaned-wisp handling.** Splash strands alpha in cells whose
level set decoupled (all phi stencil samples outside the 2h delta window -> no PLIC
normal). Fallback chain, engaged only on provably degenerate stencils:
- `PLICGeometry.C reconstructAdaptivePlanes`: phi-normal -> Youngs alpha-patch LSQ
  normal -> if also flat (|grad alpha|*h <= TOL), emplace NO plane (isolated wisp).
- `ConservativeGeometricCLSVOFAdvector::geometricPhaseFlux`: planeless mixed donor ->
  bounded donor upwind flux (`donor_alpha * integrated_flux`); orphaned `plicPlane`
  helper deleted (.C + .h).
- `MassConservedLevelSetCorrector` (2 sites, redistance segments + perimeter): skip
  planeless mixed cells (wisp adds no segment/perimeter).
Tests: 5/7 pass; only known WY regold CSVDIFFs (inflow/outflow) fail. Bit-identical
for coherent interfaces.

**Latest run (dam_break_clsvof_amr2_wisp2.*, CANCELLED by user at step ~880,
t=0.0588):** past both previous barriers, alpha in [0,1] exactly,
alpha_relative_change 6e-13, ~8500 active elements. NEW blocker: max_speed jumped
9 -> ~100 m/s at t~0.0584 in MIXED cells (inside the mask band), legitimately
throttling dt to ~6e-6 -> t=0.2 would need ~20k more steps. 100 m/s is unphysical
(surge ~1.5-10 m/s): classic mass-momentum inconsistency signature at density ratio
843 (geometric alpha transport vs momentum advection flux; literature fix = Rudman
1998 / Ghods & Herrmann consistent momentum advection). Open options:
(a) verify whether ConservativeSharpInterfaceFlowSegregated momentum advection uses
    the VOF-consistent mass flux (root-cause path),
(b) inspect Exodus frames near t=0.058 (files: dam_break_clsvof_amr2_wisp2.e + -sNNN
    restart chain, 11 files; also _masked.e and amr2.e from earlier runs),
(c) just rerun and let it crawl.

## Suggested but NOT requested (do not do unilaterally)
- libMesh::TOLERANCE audit across CLSVOF/PLIC/RhieChow.
- `examples/rising-bubble/hysing_level_set_case1.i` fails (pre-existing): needs the
  `geometric_inflow_volume_fraction`/`geometric_inflow_level_set` params added.
- n_error_buf-style dilation marker; Hysing `quick` -> `venkatakrishnan`; full Hysing
  benchmark; MULES-vs-CLSVOF dam-break comparison.

## Gotchas
- `.i` files are not in the codegraph index; `registerMooseObjectAliased` invisible to it.
- `Outputs/exodus=false` is invalid CLI syntax for a block (use `Outputs/exodus/enable=false`).
- User style: rejects tolerance-raising band-aids; wants root-cause fixes; asks before
  launching long runs.
