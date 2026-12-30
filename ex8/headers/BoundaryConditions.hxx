/*!
 * \file   headers/BoundaryConditions.hxx
 * \brief  Declaration of the boundary conditions of the thermomechanical
 * simulation
 * \copyright Copyright (C) 2021-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#pragma once
#include <functional>
#include <vector>
#include <memory>
#include "MFEMMGIS/ModelBase.hxx"
#include "MFEMMGIS/TimeStep.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UniformHeatSourceBoundaryCondition.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"

#include "Setup.hxx"
#include "RobinBC.hxx"

void apply_boundary_conditions(
    mfem_mgis::attributes::MayAbort,
    mfem_mgis::Context&,
    mfem_mgis::NonLinearEvolutionProblem& heat_transfer,
    mfem_mgis::NonLinearEvolutionProblem& mechanics,
    const TestParameters& p,
    const std::function<double(double)>& power_history,
    mfem::GridFunction* u_mech);

// Model used to manually update the source term before passing it to the
// constitutive model responsible for swelling, and the displacement field
// used by the Robin boundary condition.
class FieldUpdaterModel : public mfem_mgis::ModelBase {
 private:
  std::shared_ptr<std::vector<mfem_mgis::real>> Pow_s0;
  std::shared_ptr<std::vector<mfem_mgis::real>> Pow_s1;
  std::function<double(double)> power_history;
  mfem::GridFunction* u_mech;
  const mfem::Vector* u_mech_true;
  std::string name;

 public:
  FieldUpdaterModel(mfem_mgis::Context& ctx,
                    const mfem_mgis::FiniteElementSpacesManager& manager,
                    std::shared_ptr<std::vector<mfem_mgis::real>> pow0,
                    std::shared_ptr<std::vector<mfem_mgis::real>> pow1,
                    std::function<double(double)> history_func,
                    mfem::GridFunction* u,
                    const mfem::Vector* u_true)
      : mfem_mgis::ModelBase(ctx, manager),
        Pow_s0(pow0),
        Pow_s1(pow1),
        power_history(history_func),
        u_mech(u),
        u_mech_true(u_true),
        name("FieldUpdater") {}

  [[nodiscard]] std::string getName() const noexcept override { return name; }

  std::pair<mfem_mgis::ExitStatus,
            std::optional<mfem_mgis::ComputeNextStateOutput>>
  computeNextState(mfem_mgis::Context& ctx,
                   const mfem_mgis::TimeStep& ts) noexcept override {
    double p0 = power_history(ts.begin);
    double p1 = power_history(ts.end);

    for (auto& val : *Pow_s0) val = p0;
    for (auto& val : *Pow_s1) val = p1;
    u_mech->SetFromTrueDofs(*u_mech_true);

    return {mfem_mgis::ExitStatus::success,
            mfem_mgis::ComputeNextStateOutput{}};
  }

  [[nodiscard]] bool update(mfem_mgis::Context&) noexcept override {
    return true;
  }
  [[nodiscard]] bool revert(mfem_mgis::Context&) noexcept override {
    return true;
  }
};
