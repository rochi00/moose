//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "VOFMassFluxConsistencyResidual.h"

#include "FEProblemBase.h"
#include "MooseMesh.h"

#include <unordered_map>

registerMooseObject("NavierStokesApp", VOFMassFluxConsistencyResidual);

InputParameters
VOFMassFluxConsistencyResidual::validParams()
{
  InputParameters params = GeneralPostprocessor::validParams();
  params.addClassDescription(
      "Reports the maximum over cells of |rho_new - rho_old + div(mass_flux) * dt / V|, the "
      "discrepancy between the realized density change and the change implied by the published "
      "phase-consistent face mass flux (mass-momentum consistency residual, kg/m^3).");
  params.addParam<MooseFunctorName>(
      "mass_flux_functor",
      "rho_phi",
      "Area-integrated face mass flux published by the VOF transport, oriented along the face "
      "normal (element toward neighbor).");
  params.addRequiredParam<MooseFunctorName>("density", "Cell density functor.");
  params.addParam<MooseFunctorName>(
      "volumetric_face_flux_functor",
      "",
      "Optional per-area volumetric face flux. When given, the face mass flux is instead "
      "assembled as density(face) * volumetric_flux(face) * area, measuring the mass-balance "
      "residual of the density field with respect to that advective flux (e.g. a smoothed "
      "level-set density against the corrected transport flux).");
  params.addParam<Real>("report_threshold",
                        std::numeric_limits<Real>::max(),
                        "Print the location and density states of the maximum-residual cell to "
                        "the console when the maximum exceeds this value.");
  return params;
}

VOFMassFluxConsistencyResidual::VOFMassFluxConsistencyResidual(const InputParameters & parameters)
  : GeneralPostprocessor(parameters),
    _mass_flux(getFunctor<Real>("mass_flux_functor")),
    _density(getFunctor<Real>("density")),
    _volumetric_face_flux(getParam<MooseFunctorName>("volumetric_face_flux_functor").empty()
                              ? nullptr
                              : &getFunctor<Real>("volumetric_face_flux_functor")),
    _report_threshold(getParam<Real>("report_threshold")),
    _max_residual(0.0),
    _max_rho_old(0.0),
    _max_rho_new(0.0)
{
}

void
VOFMassFluxConsistencyResidual::execute()
{
  _max_residual = 0.0;
  _max_point = Point();
  _max_rho_old = 0.0;
  _max_rho_new = 0.0;

  const Real dt = _fe_problem.dt();
  const auto state = Moose::currentState();

  // Cell-wise divergence of the integrated face mass flux, oriented elem -> neighbor.
  std::unordered_map<dof_id_type, Real> divergence;
  for (const auto * const fi : _fe_problem.mesh().faceInfo())
  {
    // Boundary faces have no neighbor: cell-based functors (the face density) must be
    // evaluated one-sided from the element there.
    const Elem * const face_side = fi->neighborPtr() ? nullptr : fi->elemPtr();
    const Moose::FaceArg face_arg{fi,
                                  Moose::FV::LimiterType::CentralDifference,
                                  /*elem_is_upwind=*/true,
                                  /*correct_skewness=*/false,
                                  face_side,
                                  /*state_limiter=*/nullptr};
    const Real integrated_flux =
        _volumetric_face_flux
            ? _density(face_arg, state) * (*_volumetric_face_flux)(face_arg, state) * fi->faceArea()
            : _mass_flux(face_arg, state);
    if (fi->elemPtr())
      divergence[fi->elem().id()] += integrated_flux;
    if (fi->neighborPtr())
      divergence[fi->neighbor().id()] -= integrated_flux;
  }

  const Moose::StateArg old_state(1, Moose::SolutionIterationType::Time);
  for (const auto * const elem_info : _fe_problem.mesh().elemInfoVector())
  {
    const Elem * const elem = elem_info->elem();
    if (!elem->active() || elem->processor_id() != processor_id())
      continue;

    const Moose::ElemArg elem_arg{elem, /*correct_skewness=*/false};
    const Real rho_new = _density(elem_arg, state);
    const Real rho_old = _density(elem_arg, old_state);
    const Real volume = elem_info->volume() * elem_info->coordFactor();

    const auto it = divergence.find(elem->id());
    const Real flux_divergence = it == divergence.end() ? 0.0 : it->second;

    const Real residual = std::abs(rho_new - rho_old + flux_divergence * dt / volume);
    if (residual > _max_residual)
    {
      _max_residual = residual;
      _max_point = elem_info->centroid();
      _max_rho_old = rho_old;
      _max_rho_new = rho_new;
    }
  }
}

void
VOFMassFluxConsistencyResidual::finalize()
{
  const Real local_max = _max_residual;
  _communicator.max(_max_residual);

  if (_max_residual > _report_threshold && local_max == _max_residual)
    _console << name() << ": max mass-flux consistency residual " << _max_residual
             << " kg/m^3 at " << _max_point << " (rho_old " << _max_rho_old << ", rho_new "
             << _max_rho_new << ")" << std::endl;
}

PostprocessorValue
VOFMassFluxConsistencyResidual::getValue() const
{
  return _max_residual;
}
