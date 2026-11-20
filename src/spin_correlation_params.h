// SPDX-License-Identifier: LGPL-3.0-only
#ifndef HEISENBERGVMCPEPS_SPIN_CORRELATION_PARAMS_H
#define HEISENBERGVMCPEPS_SPIN_CORRELATION_PARAMS_H

#include <stdexcept>
#include <string>
#include <vector>

#include "common_params.h"
#include "qlpeps/api/config/parameter_reader.h"
#include "qlpeps/algorithm/vmc_update/model_solvers/square_spin_onehalf_j1j2_xxz_pbc.h"
#include "qlpeps/vmc_basic/point_group_projection.h"

namespace heisenberg_params {

/**
 * @brief Opt-in two-point spin correlations of the periodic square-lattice measurement.
 *
 * Measurement algorithm keys (all optional):
 * - `SpinCorrelationScope`: "None" (default), "SameRow" (one reference site, targets in its
 *   row), "AllSites" (one reference site, every target; contains the same-row data) or
 *   "SameRowAveraged" (every site is a reference, same-row targets, averaged over the
 *   references).
 * - `SpinCorrelationReferenceY`, `SpinCorrelationReferenceX`: reference site of "SameRow" and
 *   "AllSites", default (0, 0); "SameRowAveraged" ignores them.
 *
 * Enabled, the measurement writes `spin_corr_{szsz,spm,smp,sdot}_ref_row` (SameRow),
 * `..._ref` (AllSites) or `..._row_avg` (SameRowAveraged), and `spin_corr_szsz_avg`; see
 * qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC::SetReferenceCorrelations.
 *
 * Spin structure factor and energy switch of the same periodic solver (both optional):
 * - `StructureFactorMomenta`: list of `[nx, ny]` pairs, momentum q = 2 pi (nx / Lx, ny / Ly);
 *   `[[8, 8]]` is (pi, pi) on 16x16. Default: empty (off). Works with both PBC contractors.
 *   Writes `structure_factor`, `structure_factor_zz` and `structure_factor_xy`, one entry per
 *   momentum, summed over all site pairs; see
 *   qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC::SetStructureFactorMomenta.
 * - `MeasureEnergy`: default true; false skips the energy and bond-energy measurement.
 */
struct SpinCorrelationParams {
  qlpeps::ReferenceCorrelationScope scope = qlpeps::ReferenceCorrelationScope::kNone;
  size_t reference_y = 0;
  size_t reference_x = 0;
  std::vector<qlpeps::LatticeMomentum> structure_factor_momenta;
  bool measure_energy = true;

  /// Disabled.
  SpinCorrelationParams() = default;

  /**
   * @brief Read the keys from @p algorithm_file and, when enabled, validate them.
   * @throws std::invalid_argument, naming the key, for an unknown scope, a reference or momentum
   *         outside the lattice, an open boundary, a model other than SquareHeisenberg/SquareXY, or
   *         a point-group or spin-inversion projection.
   */
  SpinCorrelationParams(const char *algorithm_file, const PhysicalParams &physics,
                        const qlpeps::PointGroupProjectionParams &projection) {
    const auto values = qlpeps::config::ReadCaseParamsFile(algorithm_file);
    scope = ParseScope(qlpeps::config::ReadString(values, "SpinCorrelationScope", "None"));
    reference_y = qlpeps::config::ReadSize(values, "SpinCorrelationReferenceY", size_t{0});
    reference_x = qlpeps::config::ReadSize(values, "SpinCorrelationReferenceX", size_t{0});
    structure_factor_momenta = ReadMomenta(values);
    measure_energy = qlpeps::config::ReadBool(values, "MeasureEnergy", true);
    Validate(physics, projection);
  }

  /// Two-point spin correlations are on.
  bool Enabled() const { return scope != qlpeps::ReferenceCorrelationScope::kNone; }
  /// The scope measures from the single reference site.
  bool UsesReferenceSite() const {
    return scope == qlpeps::ReferenceCorrelationScope::kSameRow
           || scope == qlpeps::ReferenceCorrelationScope::kAllSites;
  }
  /// Any setting that only the periodic XXZ solver honours is on.
  bool NeedsPeriodicSolver() const {
    return Enabled() || !structure_factor_momenta.empty() || !measure_energy;
  }

  /// `StructureFactorMomenta`: a list of [nx, ny] pairs of non-negative integers.
  static std::vector<qlpeps::LatticeMomentum> ReadMomenta(const qlpeps::config::Json &values) {
    const char *key = "StructureFactorMomenta";
    std::vector<qlpeps::LatticeMomentum> momenta;
    if (!values.contains(key)) return momenta;
    const auto &list = values.at(key);
    const std::invalid_argument bad(std::string("Parameter '") + key +
                                    "' must be a list of [nx, ny] pairs of non-negative integers.");
    if (!list.is_array()) throw bad;
    for (const auto &pair : list) {
      if (!pair.is_array() || pair.size() != 2) throw bad;
      for (const auto &n : pair) {
        if (!n.is_number_integer() || (!n.is_number_unsigned() && n.template get<long long>() < 0)) throw bad;
      }
      momenta.push_back({pair[0].template get<size_t>(), pair[1].template get<size_t>()});
    }
    return momenta;
  }
  qlpeps::SiteIdx Reference() const { return {reference_y, reference_x}; }

  static qlpeps::ReferenceCorrelationScope ParseScope(const std::string &name) {
    if (name == "None") return qlpeps::ReferenceCorrelationScope::kNone;
    if (name == "SameRow") return qlpeps::ReferenceCorrelationScope::kSameRow;
    if (name == "AllSites") return qlpeps::ReferenceCorrelationScope::kAllSites;
    if (name == "SameRowAveraged") return qlpeps::ReferenceCorrelationScope::kSameRowAveraged;
    throw std::invalid_argument("SpinCorrelationScope must be \"None\", \"SameRow\", \"AllSites\" or "
                                "\"SameRowAveraged\"; got \"" + name + "\".");
  }

  /// A no-op when every setting is at its default.
  void Validate(const PhysicalParams &physics, const qlpeps::PointGroupProjectionParams &projection) const {
    if (!NeedsPeriodicSolver()) return;
    const std::string keys = "SpinCorrelationScope, StructureFactorMomenta and MeasureEnergy = false";
    if (physics.BoundaryCondition != qlpeps::BoundaryCondition::Periodic) {
      throw std::invalid_argument(keys + " require BoundaryCondition = Periodic; "
                                  "the OBC solvers measure their own row correlations.");
    }
    const std::string model = physics.ModelType.empty() ? "SquareHeisenberg" : physics.ModelType;
    if (model != "SquareHeisenberg" && model != "SquareXY") {
      throw std::invalid_argument(keys + " support ModelType SquareHeisenberg and SquareXY; got "
                                  + model + ".");
    }
    if (projection.group != "None" || projection.spin_inversion_parity != 0) {
      throw std::invalid_argument(keys + " are not available with point-group or "
                                  "spin-inversion projection.");
    }
    for (const auto &q : structure_factor_momenta) {
      if (q.nx >= physics.Lx || q.ny >= physics.Ly) {
        throw std::invalid_argument("StructureFactorMomenta entry [" + std::to_string(q.nx) + ", "
                                    + std::to_string(q.ny) + "] must satisfy nx < Lx = "
                                    + std::to_string(physics.Lx) + " and ny < Ly = "
                                    + std::to_string(physics.Ly) + ".");
      }
    }
    if (!UsesReferenceSite()) return;
    if (reference_y >= physics.Ly) {
      throw std::invalid_argument("SpinCorrelationReferenceY = " + std::to_string(reference_y)
                                  + " must be smaller than Ly = " + std::to_string(physics.Ly) + ".");
    }
    if (reference_x >= physics.Lx) {
      throw std::invalid_argument("SpinCorrelationReferenceX = " + std::to_string(reference_x)
                                  + " must be smaller than Lx = " + std::to_string(physics.Lx) + ".");
    }
  }

  /// Apply to the periodic solver; settings at their default leave it untouched.
  void ApplyTo(qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC &solver) const {
    if (Enabled()) solver.SetReferenceCorrelations(scope, Reference());
    if (!structure_factor_momenta.empty()) solver.SetStructureFactorMomenta(structure_factor_momenta);
    if (!measure_energy) solver.SetEnergyMeasurement(false);
  }
};

}  // namespace heisenberg_params

#endif  // HEISENBERGVMCPEPS_SPIN_CORRELATION_PARAMS_H
