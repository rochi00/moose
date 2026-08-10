//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "BlockRestrictable.h"
#include "FaceArgInterface.h"
#include "FaceCenteredMapFunctor.h"
#include "GeneralUserObject.h"
#include "MooseLinearVariableFV.h"
#include "NonADFunctorInterface.h"
#include "PLICGeometry.h"

#include <unordered_map>

class ElemInfo;
class FaceInfo;
class LinearSystem;

/**
 * Advances a volume fraction and level set with the two-dimensional geometric CLSVOF algorithm
 * of Sussman and Puckett. This implementation supports distributed, two-to-one adaptive
 * Cartesian quadrilateral meshes with prescribed inflow and zero-gradient outflow boundaries.
 */
class ConservativeGeometricCLSVOFAdvector : public GeneralUserObject,
                                            public NonADFunctorInterface,
                                            public BlockRestrictable,
                                            public FaceArgProducerInterface
{
public:
  static InputParameters validParams();

  ConservativeGeometricCLSVOFAdvector(const InputParameters & params);

  void initialSetup() override;
  void meshChanged() override;
  void initialize() override {}
  void execute() override {}
  void finalize() override {}

  void prepareTimestep();
  void advance(Real dt, Real timestep_weight, bool x_first);
  void finalizeTimestep();

  const SolverSystemName & systemName() const { return _system_name; }
  const SolverSystemName & levelSetSystemName() const { return _level_set_system_name; }
  const VariableName & variableName() const { return _variable_name; }
  const VariableName & levelSetVariableName() const { return _level_set_variable_name; }
  const MooseFunctorName & faceFluxName() const { return _face_flux_name; }
  Real alphaResidual() const { return _alpha_residual; }
  Real levelSetResidual() const { return _level_set_residual; }

private:
  struct CellValues
  {
    Real alpha = 0.0;
    Real phi = 0.0;
  };

  using ValueMap = std::unordered_map<dof_id_type, CellValues>;
  using FluxMap = std::unordered_map<dof_id_type, Real>;

  void cacheSystemData();
  void validateMesh() const;
  void initializeFluxStorage();
  void restoreTimestepOldState();
  void sweep(unsigned int axis, bool first_sweep, Real dt, Real timestep_weight);
  ValueMap currentCellValues() const;
  void setCurrentCellValues(const ValueMap & values);
  unsigned int faceAxis(const FaceInfo & fi) const;
  void buildPLICPlanes();
  const NS::PLIC::Plane & plicPlane(const ElemInfo & donor) const;
  Real geometricPhaseFlux(const FaceInfo & fi,
                          const ElemInfo & donor,
                          Real donor_alpha,
                          Real volumetric_flux,
                          Real dt) const;
  Real levelSetFlux(const FaceInfo & fi,
                    const ElemInfo & donor,
                    Real donor_phi,
                    Real volumetric_flux,
                    Real dt) const;
  Real rhoPhi(const FaceInfo & fi, Real alpha_flux, Real volumetric_flux) const;
  bool hasFaceSide(const FaceInfo & fi, bool fi_elem_side) const override;

  const SolverSystemName _system_name;
  const VariableName _variable_name;
  const SolverSystemName _level_set_system_name;
  const VariableName _level_set_variable_name;
  const MooseFunctorName _face_flux_name;
  const Moose::Functor<Real> & _face_flux;
  const Moose::Functor<Real> & _liquid_density;
  const Moose::Functor<Real> & _gas_density;
  const Moose::Functor<Real> * const _inflow_volume_fraction;
  const Moose::Functor<Real> * const _inflow_level_set;
  const unsigned int _plane_offset_iterations;
  const Real _boundedness_tolerance;

  FaceCenteredMapFunctor<Real, std::unordered_map<dof_id_type, Real>> _alpha_phi;
  FaceCenteredMapFunctor<Real, std::unordered_map<dof_id_type, Real>> _rho_phi;

  MooseLinearVariableFVReal * _alpha_var = nullptr;
  MooseLinearVariableFVReal * _level_set_var = nullptr;
  LinearSystem * _alpha_system = nullptr;
  LinearSystem * _level_set_system = nullptr;
  unsigned int _alpha_sys_num = libMesh::invalid_uint;
  unsigned int _alpha_var_num = libMesh::invalid_uint;
  unsigned int _level_set_sys_num = libMesh::invalid_uint;
  unsigned int _level_set_var_num = libMesh::invalid_uint;

  ValueMap _previous_outer_values;
  NS::PLIC::PlaneMap _plic_planes;
  Real _alpha_residual = 1.0;
  Real _level_set_residual = 1.0;
};
