// SPDX-License-Identifier: LGPL-3.0-only
#ifndef HEISENBERGVMCPEPS_SPIN_CORRELATION_PARAMS_H
#define HEISENBERGVMCPEPS_SPIN_CORRELATION_PARAMS_H

#include <stdexcept>
#include <string>

#include "common_params.h"
#include "qlpeps/api/config/parameter_reader.h"
#include "qlpeps/algorithm/vmc_update/model_solvers/square_spin_onehalf_j1j2_xxz_pbc.h"
#include "qlpeps/vmc_basic/point_group_projection.h"

namespace heisenberg_params {

/**
 * @brief Opt-in reference-site spin correlations of the periodic square-lattice measurement.
 *
 * Measurement algorithm keys (all optional):
 * - `SpinCorrelationScope`: "None" (default), "SameRow" (targets in the reference row) or
 *   "AllSites" (every site; contains the same-row data).
 * - `SpinCorrelationReferenceY`, `SpinCorrelationReferenceX`: reference site, default (0, 0).
 *
 * Enabled, the measurement writes `spin_corr_{szsz,spm,smp,sdot}_ref_row` (SameRow) or
 * `..._ref` (AllSites) and `spin_corr_szsz_avg`; see
 * qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC::SetReferenceCorrelations.
 */
struct SpinCorrelationParams {
  qlpeps::ReferenceCorrelationScope scope = qlpeps::ReferenceCorrelationScope::kNone;
  size_t reference_y = 0;
  size_t reference_x = 0;

  /// Disabled.
  SpinCorrelationParams() = default;

  /**
   * @brief Read the keys from @p algorithm_file and, when enabled, validate them.
   * @throws std::invalid_argument, naming the key, for an unknown scope, a reference outside the
   *         lattice, an open boundary, a model other than SquareHeisenberg/SquareXY, or a
   *         point-group or spin-inversion projection.
   */
  SpinCorrelationParams(const char *algorithm_file, const PhysicalParams &physics,
                        const qlpeps::PointGroupProjectionParams &projection) {
    const auto values = qlpeps::config::ReadCaseParamsFile(algorithm_file);
    scope = ParseScope(qlpeps::config::ReadString(values, "SpinCorrelationScope", "None"));
    reference_y = qlpeps::config::ReadSize(values, "SpinCorrelationReferenceY", size_t{0});
    reference_x = qlpeps::config::ReadSize(values, "SpinCorrelationReferenceX", size_t{0});
    Validate(physics, projection);
  }

  bool Enabled() const { return scope != qlpeps::ReferenceCorrelationScope::kNone; }
  qlpeps::SiteIdx Reference() const { return {reference_y, reference_x}; }

  static qlpeps::ReferenceCorrelationScope ParseScope(const std::string &name) {
    if (name == "None") return qlpeps::ReferenceCorrelationScope::kNone;
    if (name == "SameRow") return qlpeps::ReferenceCorrelationScope::kSameRow;
    if (name == "AllSites") return qlpeps::ReferenceCorrelationScope::kAllSites;
    throw std::invalid_argument("SpinCorrelationScope must be \"None\", \"SameRow\" or \"AllSites\"; got \""
                                + name + "\".");
  }

  /// A no-op when disabled.
  void Validate(const PhysicalParams &physics, const qlpeps::PointGroupProjectionParams &projection) const {
    if (!Enabled()) return;
    if (physics.BoundaryCondition != qlpeps::BoundaryCondition::Periodic) {
      throw std::invalid_argument("SpinCorrelationScope requires BoundaryCondition = Periodic; "
                                  "the OBC solvers measure their own row correlations.");
    }
    const std::string model = physics.ModelType.empty() ? "SquareHeisenberg" : physics.ModelType;
    if (model != "SquareHeisenberg" && model != "SquareXY") {
      throw std::invalid_argument("SpinCorrelationScope supports ModelType SquareHeisenberg and SquareXY; got "
                                  + model + ".");
    }
    if (projection.group != "None" || projection.spin_inversion_parity != 0) {
      throw std::invalid_argument("SpinCorrelationScope is not available with point-group or "
                                  "spin-inversion projection.");
    }
    if (reference_y >= physics.Ly) {
      throw std::invalid_argument("SpinCorrelationReferenceY = " + std::to_string(reference_y)
                                  + " must be smaller than Ly = " + std::to_string(physics.Ly) + ".");
    }
    if (reference_x >= physics.Lx) {
      throw std::invalid_argument("SpinCorrelationReferenceX = " + std::to_string(reference_x)
                                  + " must be smaller than Lx = " + std::to_string(physics.Lx) + ".");
    }
  }

  /// Apply to the periodic solver; leaves it untouched when disabled.
  void ApplyTo(qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC &solver) const {
    if (Enabled()) solver.SetReferenceCorrelations(scope, Reference());
  }
};

}  // namespace heisenberg_params

#endif  // HEISENBERGVMCPEPS_SPIN_CORRELATION_PARAMS_H
