# Level-Set Integration Plan for the Low-Mach Solidification Method

## Purpose

The level set should replace the VOF gas/PCM material indicator. It should not replace the
enthalpy-derived liquid fraction.

| Field | Role |
|---|---|
| `level_set_phi` | Signed distance to the gas/PCM free surface; positive in the PCM |
| `alpha = H(level_set_phi)` | Regularized PCM material fraction used by the thermodynamic closure |
| `low_mach_liquid_fraction` | Diffuse solid/liquid transition inside the PCM |

This separation follows
[`low_mach_enthalpy_complete_solution_algorithm.md`](low_mach_enthalpy_complete_solution_algorithm.md):
the level set tracks the gas/PCM interface, while the enthalpy method and liquid fraction represent
melting and solidification inside the PCM.

The existing `LowMachEnthalpyThermodynamicsFunctorMaterial` already accepts an arbitrary gas/PCM
`material_fraction` functor. Consequently, `alpha` can be changed from a transported VOF variable to
a regularized-Heaviside functor constructed from `level_set_phi` without changing the thermodynamic
formulas.

## Recommended First Integration

Use
[`complete_melting_free_surface.i`](modules/navier_stokes/test/tests/finite_volume/solidification/low_mach_enthalpy/complete_melting_free_surface.i)
as the first coupled level-set case. It currently transports `alpha` with the conservative VOF
physics.

Replace the VOF material-indicator system with the following components:

1. Add a linear finite-volume variable named `level_set_phi` in a dedicated level-set system.
2. Initialize it as a signed-distance field. For the current one-dimensional case, whose initial
   interface is at `x = 0.5`, use

   ```text
   level_set_phi = 0.5 - x
   ```

   so the PCM side is positive and the gas side is negative.
3. Define `alpha` as the regularized Heaviside of `level_set_phi`. Use the two-cell interface
   half-width specified by the algorithm document.
4. Transport `level_set_phi` using:

   - `LinearFVTimeDerivative`;
   - `LinearFVMaterialAdvection`;
   - bounded CUI/`quick` interpolation;
   - the pressure-corrected `vof_transport_phi` volumetric face flux.

5. Add a `MassConservedLevelSetCorrector` with:

   ```text
   level_set_variable = level_set_phi
   material_fraction = alpha
   material_density = pcm_phase_density
   volumetric_face_flux = vof_transport_phi
   ```

6. Replace `alpha_system` with the level-set system in the executioner's
   `active_scalar_systems` list.
7. Leave the existing temporary-density, enthalpy, low-Mach divergence, momentum, pressure, and
   liquid-fraction components unchanged for the first test.

The density supplied to the level-set corrector must be the PCM phase density

$$
\rho_{\mathrm{PCM}}
=
\rho^S(1-\varphi)+\rho^L\varphi.
$$

The mass corrected by the level-set projection is then

$$
\int_\Omega H(\phi)\rho_{\mathrm{PCM}}\,dV
=
\int_\Omega
\left[
\rho^L H\varphi+\rho^S(H-H\varphi)
\right]dV,
$$

which is the PCM mass defined by the solidification algorithm.

## Existing Support

The principal execution and AMR components are already present:

- `ReducedPressurePIMPLE` discovers a `MassConservedLevelSetCorrector` attached to an active scalar
  system.
- It solves and corrects the level set before the temporary-density and enthalpy equations in each
  low-Mach outer sweep.
- It verifies that the material-indicator and temporary-density equations use the same volumetric
  face flux.
- `MassConservedLevelSetCorrector` restores signed distance and applies a uniform interface shift to
  satisfy the density-weighted PCM-mass constraint.
- `LevelSetInterfaceMarker` can refine a cell-width-scaled band around the interface and can
  conservatively transfer and reconstruct the level-set time-history states after mesh changes.

Thus, the first integration should mainly be a new coupled input and regression test, rather than a
new level-set framework.

## Why the Quadratic Semi-Lagrangian Kernel Is Not the First Coupled Path

`LinearFVQuadraticSemiLagrangianAdvection` correctly approximates the material-advection equation
and performed well in the isolated distorted-circle tests, but it is not yet a direct replacement
for the CUI transport inside `ReducedPressurePIMPLE`:

1. It evaluates its velocity functors at the physical time-step old state. The solidification
   algorithm requires the current outer-iteration velocity on the second fixed-point sweep.
2. The executioner currently recognizes the level-set active-scalar path through the deferred-
   correction `LinearFVMaterialAdvection` kernel.
3. It does not expose or identify the pressure-corrected volumetric face flux used by the mass
   equation.
4. Its nonperiodic boundary treatment clamps departure points to the domain. The coupled free-
   surface problem needs explicit inflow and outflow level-set behavior.

Using the bounded CUI material-advection kernel first is both the smaller change and the path that
matches the transport scheme specified in the implementation document. A semi-Lagrangian coupled
path can be added later by separating the transported variable's true old state from the velocity's
current outer-iteration state and by defining its executioner and boundary contracts explicitly.

## Paper-Fidelity Gaps

### Independently Transported Heaviside

The paper transports both `phi` and a bounded smooth Heaviside field `H` during every fixed-point
sweep. It rebuilds `H` from the final redistanced level set only after completing the fixed-point
loop.

The simplest current MOOSE integration instead reconstructs `alpha = H(level_set_phi)` immediately
after level-set correction and uses that field in the mass, enthalpy, and flow closures. This is a
reasonable first coupled implementation, but it is not an exact reproduction of the paper's
intermediate transported-Heaviside state.

A paper-faithful second stage would require:

- a separate bounded `H` transport system using the same material-advection operator and
  volumetric flux as `level_set_phi`;
- use of the transported `H` inside each fixed-point sweep;
- an executioner acceptance hook that resets `H = H(level_set_phi)` after the final sweep;
- reconstruction of EOS density and material properties after that final synchronization.

### Surface Tension

The paper evaluates curvature using the midpoint level set

$$
\phi^{n+1/2,k+1}
=
\frac{1}{2}\left(\phi^{n+1,k+1}+\phi^n\right)
$$

and multiplies the localized force by the liquid fraction so that a gas/solid interface does not
receive a liquid/gas surface-tension force.

The current sharp-interface Rhie-Chow implementation calculates normals and curvature from the
configured volume-fraction functor. Therefore, exact level-set surface tension still requires a
separate surgical extension that:

- computes normals and curvature from the midpoint, redistanced level set;
- uses the mollified level-set Heaviside gradient to localize the force;
- includes the liquid-fraction and density prefactor from the algorithm;
- preserves the existing balanced pressure/surface-tension discretization.

Surface tension should remain disabled in the first complete-melting level-set validation so it
does not obscure the interface-transport and phase-change-volume checks.

### Mass-Correction Coupling

The level-set corrector uses the PCM density associated with the current liquid fraction. The
enthalpy solve can subsequently change that liquid fraction and density during the same outer
sweep. Exact PCM-mass consistency is therefore a coupled fixed-point property, not merely a
postprocessing correction.

The correct procedure is to let the complete level-set, mass, enthalpy, divergence, and flow sweep
converge together. Applying an isolated level-set shift after the accepted enthalpy solve would
change `H` without consistently rebuilding the mass, enthalpy, and momentum updates.

## Interface Width and AMR

`MassConservedLevelSetCorrector` currently uses one scalar `interface_width`. For an adaptive mesh,
the regularized-Heaviside functor and the corrector must use exactly the same width.

The initial AMR strategy should therefore:

1. choose the width from the finest interface-cell size;
2. keep the complete Heaviside transition band refined to that level using
   `LevelSetInterfaceMarker`;
3. use the same width in `alpha`, `MassConservedLevelSetCorrector`, and conservative AMR transfer;
4. verify all time-history states after every mesh change.

This avoids introducing a spatially varying Heaviside width before the mass-correction formula
supports the same definition.

## Verification Sequence

### 1. Complete Melting on a Uniform Mesh

Create `complete_melting_free_surface_level_set.i` from the existing VOF case, with surface tension
and AMR disabled.

The initial PCM occupies a length of `0.5`, with solid density `8`, so its mass is

$$
m_{\mathrm{PCM}}=0.5\times8=4.
$$

After complete melting at liquid density `6`, the required liquid volume is

$$
V_L=\frac{4}{6}=\frac{2}{3}.
$$

The final gas/PCM interface should therefore move from `x = 0.5` to approximately `x = 2/3`.

Verify:

- PCM mass conservation;
- final interface position;
- completion of melting;
- bounded and correctly signed bulk level-set states;
- signed-distance error near the interface;
- EOS synchronization;
- low-Mach divergence residual;
- serial/MPI agreement.

### 2. Equal-Density Negative Control

Set `rho_solid = rho_liquid`. The phase-change divergence source and free-surface displacement must
both vanish while the enthalpy front still evolves.

### 3. Expansion and Shrinkage

Run both density orderings and verify that the free surface moves in the direction and by the amount
required by PCM mass conservation.

### 4. AMR

Only after the uniform coupled case passes, enable the interface marker and verify:

- invariant PCM mass through refinement and coarsening;
- preservation of every time-history state;
- unchanged interface position and convergence behavior relative to the uniform fine-grid result;
- serial/distributed equivalence.

### 5. Surface Tension

Add midpoint-level-set curvature and the liquid-fraction-weighted surface-tension force only after
the transport, thermodynamics, low-Mach volume change, and AMR paths are independently verified.

## Immediate Implementation Boundary

The correct first milestone is the uniform-mesh, zero-surface-tension
`complete_melting_free_surface_level_set.i` regression using CUI level-set transport and the existing
mass-conserved redistance projection. It should reuse the current low-Mach thermodynamics, common
mass flux, enthalpy Newton solve, divergence source, and momentum/pressure systems without changing
their formulas.

Independent `H` transport, quadratic semi-Lagrangian coupling, exact level-set surface tension, and
AMR should remain separate follow-up changes so that each discrepancy has a focused verification
case.
