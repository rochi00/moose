# PLIC Robustness Plan: Hardening + Sussman-Puckett Gap Closures

Branch: `solidification` (geometric CLSVOF path). Written 2026-08-12 after the diagnostic
arc that root-caused the dam-break velocity artifacts. Companion references: the S-CLSVOF
validation (`dam_break_sclsvof.i`, bit-parity with the MULES benchmark and AMR2 to t=0.2)
and the static reservoir well-balancedness harness (`static_reservoir_clsvof.i`).

## Background: how Sussman-Puckett couple the fields, and where we deviate

Per-step S-P loop: (1) advect both alpha (geometric PLIC) and phi (scalar); (2) truncate
F to exactly 0/1 wherever phi says deep pure phase (wisps deleted by design, tiny local
mass edit); (3) reconstruct with normals from phi, intercepts enforcing F; (4) reinitialize
phi as the exact distance to the reconstructed interface, computed cell-by-cell against
segments in a small neighborhood block, narrow band only; (5) signs from the now-coherent
fields.

We match the skeleton (geometric alpha transport with phi normals, alpha-enforced
intercepts, phi redistanced to the PLIC interface) but deviate on the two load-bearing
robustness provisions:

- Gap 1 (locality): our redistancing takes the global minimum distance over ALL segments
  for ALL cells; one incoherent segment corrupts phi domain-wide (measured: 0.4 h phi
  corruption, 90-170 kg/m^3 smoothed-density pulses).
- Gap 2 (coherence): our coupling is strictly one-way (phi <- alpha; alpha never edited),
  so wisp/film strands (e.g. wall films with alpha ~ 0.01-0.04 and phi < 0) persist and
  re-inject error every step. S-P's truncation prevents this at the cost of exact mass;
  the modern synthesis is conservative absorption (redistribute, not delete).

## Issue inventory (all evidenced on this branch)

| #  | Issue                                                                 | Status |
|----|-----------------------------------------------------------------------|--------|
| R1 | Round-off alpha cells spawn PLIC planes (1e-12 classification)        | FIXED (1e-8, PLICGeometry.C reconstructAdaptivePlanes) |
| R2 | Corrector hard-errors on round-off alpha excursions post-AMR          | FIXED (1e-9 roundoff_tolerance, MassConservedLevelSetCorrector.C x2 sites) |
| R3 | Face-aligned interface crashes NS::PLIC::interfaceSegment             | FIXED (clip-based segment; zero-segment case kept graceful) |
| R4 | AMR transfer hard-errors on planeless coarse parents                  | FIXED (cell-average level-set fallback in the stencil sampling) |
| R5 | phi-normal quality never validated (fraction error computed, unused)  | FIXED (LVIRA neighborhood-RMS demotion ladder, threshold 0.25) |
| R6 | Global-min distance: domain-wide corruption from one bad segment      | FIXED (narrow band + spatial hash + coherence gates; redistance_band_radius param, tests opt into 1e3 for global-exactness validation; far field keeps advected phi) |
| R7 | One-way alpha->phi coherence: persistent wisp/film incoherence        | OPEN (gap 2, Phase C next) |

## Phase A: root-fix the worked-around kernels (R3, R4, R5)

- A1 Clip-based interfaceSegment (PLICGeometry.C): derive the segment from the boundary
  of the clipped polygon instead of line-cell intersection predicates; well-defined for
  every alpha in (tol, 1-tol); delete the failure path.
  Verify: static reservoir with the face-aligned 0.25-offset runs clean; level-set
  translation/vortex tests bit-identical.
- A2 Planeless-coarse-parent tolerance in the reconstructAdaptivePlanes AMR transfer
  contract: per-cell injection fallback instead of mooseError.
  Verify: S-CLSVOF AMR2 with conservative_prolongation=true runs; amr_smooth_pulse and
  conservative_prolongation_affine unchanged.
- A3 Error-scored normal ladder: accept the phi-normal plane only if
  |reconstructed_fraction - alpha| < tol; else retry Youngs-LSQ (exists); else wisp.
  ELVIRA is a later optional rung (out of scope).
  Verify: translation/distorted-circle suites bit-identical where phi-normals are
  healthy; wall-film cells demoted to Youngs/wisp (log counts).

## Phase B: gap closure 1 - block-local narrow-band redistancing (R6)

- B1 Spatial-hashed local distance in reconstructFromCoupledVolumeFraction: bin segments
  by position; per-cell min distance over segments within radius R only. Parameter
  redistance_band_radius, default interface_width + 4 h_local (covers H_eps and the
  marker's 6-cell coarsen band). Also retires the O(N_cells x N_segments) global scan.
- B2 Far-field saturation: cells with no segment within R get sign(alpha - 1/2) * R
  (H_eps saturated, marker band monotone).
- B3 Coherence-gated admission: a segment enters the distance set only if it connects to
  a neighbor cell's segment (endpoint gap < kappa h) or its cell lies in the previous phi
  band; isolated segments are wisps. Generalizes R1 from amplitude noise to geometric
  noise.
  Verify: static reservoir fixed point <= ~1e-12 h per step (uniform + AMR2);
  amr_smooth_pulse conservation bit-identical; dam-break wall-film segments no longer
  perturb phi (report mode probe).

## Phase C: gap closure 2 - conservative wisp absorption (R7)

- C1 Post-transport absorption pass (advector): cells with alpha below the 1e-8
  classification floor AND incoherent (planeless / out of band) transfer their fraction
  to the steepest-alpha face neighbor; exact conservation by construction (transfer, not
  clip); mirrored on the 1-alpha side; per-step counts logged.
- C2 Scope: the alpha ~ 0.01-0.04 wall films are physical-ish liquid and are NOT
  absorbed; they stay in alpha, and B3 merely stops them from polluting phi. Only
  sub-classification noise is absorbed. This is the mass-exact upgrade of S-P truncation.
  Verify: total_alpha bit-constant; inflow/outflow conservation tests; wisp counts
  bounded in the dam break.

## Phase D: integration validation

1. Static reservoir (uniform + AMR2, including the face-aligned config): fixed point +
   well-balanced.
2. Full level-set test suite pass/regold audit.
3. Geometric CLSVOF dam-break AMR2 rerun (diffuse S-P momentum configuration): compare
   against the 40-52 m/s pre-fix baseline and the 1.5-2.2 m/s S-CLSVOF/MULES references.
4. navier_stokes solidification/level-set test directories green.

## Ordering and scope

A first (small, independent, de-risks B/C: B needs A1 segments, C reuses A3 wisp
classification and B3 coherence predicates), then B, then C, then D. Files touched:
PLICGeometry.{h,C}, MassConservedLevelSetCorrector.{h,C},
ConservativeGeometricCLSVOFAdvector.C. No physics/momentum-side changes.

Non-goals: ELVIRA/MOF, contact-angle wall model, GFM pressure coupling, momentum-side
changes.

## Session context worth keeping

- The velocity-artifact chain in the geometric path was: (i) sharp rho(alpha) momentum ->
  fresh-cell pressure impulses (100-700 m/s bursts); (ii) diffuse rho(H_eps(phi))
  momentum -> u x (mass imbalance) band forcing (~170 kg/m^3/step) fixed by the
  non-conservative option-B form; (iii) residual band jets traced to R1/R6/R7
  reconstruction incoherence. Mass-flux consistency of the transport itself was measured
  exact (~1e-9 kg/m^3) throughout.
- Diagnostics available: VOFMassFluxConsistencyResidual (sharp + smoothed modes),
  static_reservoir_clsvof.i, report=true on the corrector.
