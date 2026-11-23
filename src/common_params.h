// SPDX-License-Identifier: LGPL-3.0-only

/*
* Author: Hao-Xin Wang<wanghaoxin1996@gmail.com>
* Creation Date: 2024-12-19
*
* Description: Common physical and numerical parameters shared across different algorithms.
*/

#ifndef HEISENBERGVMCPEPS_COMMON_PARAMS_H
#define HEISENBERGVMCPEPS_COMMON_PARAMS_H

#include "qlmps/case_params_parser.h"
#include "qlpeps/api/config/contractor_params_parser.h"
#include "qlpeps/api/config/monte_carlo_params_parser.h"
#include "qlpeps/algorithm/loop_update/loop_update.h"
#include "qlpeps/one_dim_tn/boundary_mps/bmps_truncate_params.h"
#include "qlpeps/algorithm/simple_update/simple_update.h"
#include "qlpeps/algorithm/vmc_update/monte_carlo_peps_params.h"
#include "qlpeps/base/boundary_condition.h"
#include "qlpeps/two_dim_tn/tensor_network_2d/trg/trg_truncate_params.h"
#include "qlpeps/two_dim_tn/tensor_network_2d/hotrg/hotrg_truncate_params.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace heisenberg_params {

/**
 * @brief Resolve a renamed JSON key: prefer new_key, fall back to old_key with warning.
 *
 * - If both keys exist, throws (ambiguous).
 * - If only old_key exists, prints a deprecation warning to stderr and returns old_key.
 * - Otherwise returns new_key (caller uses its default if absent).
 */
inline std::string ResolveKeyAlias(
    qlmps::CaseParamsParserBasic &parser,
    const std::string &new_key,
    const std::string &old_key,
    const std::string &context = "") {
  const bool has_new = parser.Has(new_key);
  const bool has_old = parser.Has(old_key);
  if (has_new && has_old) {
    throw std::invalid_argument(
        "Ambiguous: both '" + old_key + "' (deprecated) and '" + new_key +
        "' are present. Remove '" + old_key + "'.");
  }
  if (has_old) {
    std::cerr << "[warn] JSON key '" << old_key << "' is deprecated; use '"
              << new_key << "' instead.";
    if (!context.empty()) std::cerr << " " << context;
    std::cerr << std::endl;
    return old_key;
  }
  return new_key;
}

/**
 * @brief Parse CG tolerance with legacy sqrt() auto-conversion.
 *
 * New key `CGRelativeTolerance` is in norm-space (matches upstream).
 * Old key `CGTol` was in squared-residual space; its value is auto-sqrt'd.
 */
inline double ParseCGRelativeTolerance(
    qlmps::CaseParamsParserBasic &parser,
    double default_value) {
  const bool has_new = parser.Has("CGRelativeTolerance");
  const bool has_old = parser.Has("CGTol");
  if (has_new && has_old) {
    throw std::invalid_argument(
        "Ambiguous: both 'CGTol' (deprecated) and 'CGRelativeTolerance' "
        "are present. Remove 'CGTol'.");
  }
  if (has_old) {
    const double old_val = parser.ParseDouble("CGTol");
    const double converted = std::sqrt(old_val);
    std::cerr << "[warn] JSON key 'CGTol' is deprecated; use "
                 "'CGRelativeTolerance' instead. Auto-converting: sqrt("
              << old_val << ") = " << converted << std::endl;
    return converted;
  }
  return parser.ParseDoubleOr("CGRelativeTolerance", default_value);
}

inline std::string TrimAsciiWhitespace(std::string s) {
  auto is_space = [](unsigned char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v';
  };
  while (!s.empty() && is_space(static_cast<unsigned char>(s.front()))) s.erase(s.begin());
  while (!s.empty() && is_space(static_cast<unsigned char>(s.back()))) s.pop_back();
  return s;
}

inline std::vector<std::string> SplitCsvTokens(
    const std::string &csv,
    const std::string &key_name) {
  const std::string trimmed_csv = TrimAsciiWhitespace(csv);
  if (trimmed_csv.empty()) {
    throw std::invalid_argument(key_name + " must not be empty.");
  }
  if (trimmed_csv.front() == ',' || trimmed_csv.back() == ',') {
    throw std::invalid_argument(key_name + " has malformed leading/trailing comma.");
  }

  std::vector<std::string> tokens;
  std::stringstream stream(trimmed_csv);
  std::string token;
  while (std::getline(stream, token, ',')) {
    token = TrimAsciiWhitespace(token);
    if (token.empty()) {
      throw std::invalid_argument(key_name + " contains an empty item.");
    }
    tokens.push_back(token);
  }
  if (tokens.empty()) {
    throw std::invalid_argument(key_name + " must not be empty.");
  }
  return tokens;
}

inline std::vector<double> ParsePositiveDoubleCsv(
    const std::string &csv,
    const std::string &key_name) {
  const auto tokens = SplitCsvTokens(csv, key_name);
  std::vector<double> values;
  values.reserve(tokens.size());
  for (const auto &token : tokens) {
    size_t parsed_len = 0;
    double value = 0.0;
    try {
      value = std::stod(token, &parsed_len);
    } catch (const std::exception &) {
      throw std::invalid_argument(key_name + " has invalid floating-point item: '" + token + "'.");
    }
    if (parsed_len != token.size()) {
      throw std::invalid_argument(key_name + " has malformed floating-point item: '" + token + "'.");
    }
    if (value <= 0.0) {
      throw std::invalid_argument(key_name + " requires all values > 0.");
    }
    values.push_back(value);
  }
  return values;
}

inline std::vector<size_t> ParsePositiveSizeTCsv(
    const std::string &csv,
    const std::string &key_name) {
  const auto tokens = SplitCsvTokens(csv, key_name);
  std::vector<size_t> values;
  values.reserve(tokens.size());
  for (const auto &token : tokens) {
    size_t parsed_len = 0;
    long long value = 0;
    try {
      value = std::stoll(token, &parsed_len);
    } catch (const std::exception &) {
      throw std::invalid_argument(key_name + " has invalid integer item: '" + token + "'.");
    }
    if (parsed_len != token.size()) {
      throw std::invalid_argument(key_name + " has malformed integer item: '" + token + "'.");
    }
    if (value <= 0) {
      throw std::invalid_argument(key_name + " requires all values > 0.");
    }
    values.push_back(static_cast<size_t>(value));
  }
  return values;
}

inline qlpeps::BoundaryCondition ParseBoundaryCondition(const std::string &value) {
  std::string key = TrimAsciiWhitespace(value);
  std::transform(key.begin(), key.end(), key.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (key == "open" || key == "obc") return qlpeps::BoundaryCondition::Open;
  if (key == "periodic" || key == "pbc") return qlpeps::BoundaryCondition::Periodic;
  throw std::invalid_argument("BoundaryCondition must be Open/OBC or Periodic/PBC.");
}

/**
 * @brief Contraction backend used for periodic boundary conditions.
 *
 * TRG is the historical default and only accepts square lattices with linear
 * size 2^k or 3*2^k. HOTRG accepts any rows x cols with both dimensions >= 2.
 */
enum class PBCContractorKind {
  TRG,
  HOTRG,
};

/** @brief Parse the `PBCContractor` value; accepts "TRG" and "HOTRG" case-insensitively. */
inline PBCContractorKind ParsePBCContractorKind(const std::string &value) {
  std::string key = TrimAsciiWhitespace(value);
  std::transform(key.begin(), key.end(), key.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (key == "trg") return PBCContractorKind::TRG;
  if (key == "hotrg") return PBCContractorKind::HOTRG;
  throw std::invalid_argument("PBCContractor must be TRG or HOTRG.");
}

/**
 * @brief Read the optional `PBCContractor` key from an algorithm parameter file.
 *
 * The key is optional and defaults to TRG, so parameter files written before
 * HOTRG existed keep selecting the TRG backend.
 */
inline PBCContractorKind ReadPBCContractorKind(const qlpeps::config::Json &values) {
  return ParsePBCContractorKind(qlpeps::config::ReadString(values, "PBCContractor", "TRG"));
}

using qlpeps::config::ParseCompressMPSScheme;

enum class InitialConfigStrategy {
  Random,
  Neel,
  ThreeSublatticePolarizedSeed
};

inline InitialConfigStrategy ParseInitialConfigStrategy(const std::string &value) {
  std::string key = TrimAsciiWhitespace(value);
  std::transform(key.begin(), key.end(), key.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (key == "random") return InitialConfigStrategy::Random;
  if (key == "neel") return InitialConfigStrategy::Neel;
  if (key == "threesublatticepolarizedseed") {
    return InitialConfigStrategy::ThreeSublatticePolarizedSeed;
  }
  throw std::invalid_argument(
      "InitialConfigStrategy must be Random, Neel, or ThreeSublatticePolarizedSeed.");
}

/**
 * @brief Whether the `WarmUp` sweeps run, given where the initial configuration came from.
 *
 * Same JSON spelling as the finite-size t-J application.
 */
enum class WarmUpPolicy {
  kIfRandom,  ///< Default: skip `WarmUp` when the configuration was loaded from disk.
  kAlways,    ///< Always run `WarmUp` sweeps, also after loading; `WarmUp=0` runs none.
};

inline WarmUpPolicy ParseWarmUpPolicy(const std::string &value) {
  const std::string key = TrimAsciiWhitespace(value);
  if (key == "IfRandom") return WarmUpPolicy::kIfRandom;
  if (key == "Always") return WarmUpPolicy::kAlways;
  throw std::invalid_argument("WarmUpPolicy must be \"IfRandom\" or \"Always\", got \"" + key + "\".");
}

/**
 * @brief Shared advanced-stop controls used by update drivers.
 *
 * Semantics:
 * - Convergence gate is (energy criterion) AND (lambda criterion).
 * - Gate must pass for @ref patience consecutive sweeps.
 * - Advanced stop is allowed only after @ref min_steps sweeps.
 */
struct AdvancedStopOptions {
  double energy_abs_tol = 1e-8;   ///< Absolute energy tolerance.
  double energy_rel_tol = 1e-10;  ///< Relative energy tolerance.
  double lambda_rel_tol = 1e-6;   ///< Relative lambda-drift tolerance.
  size_t patience = 3;            ///< Required consecutive gate passes.
  size_t min_steps = 10;          ///< Minimum executed sweeps before stopping.
};

/**
 * @brief Parse AdvancedStop* keys with explicit-false precedence.
 *
 * Activation rule:
 * - Enabled when `AdvancedStopEnabled=true`.
 * - Auto-enabled when any AdvancedStop tuning key exists.
 * - If `AdvancedStopEnabled=false` exists explicitly, advanced-stop is disabled
 *   even if tuning keys are present.
 */
inline std::optional<AdvancedStopOptions> ParseAdvancedStopOptions(
    qlmps::CaseParamsParserBasic &parser) {
  const bool has_advanced_stop_enabled_key = parser.Has("AdvancedStopEnabled");
  const bool advanced_stop_enabled = parser.ParseBoolOr("AdvancedStopEnabled", false);
  const bool has_advanced_stop_tuning_key =
      parser.Has("AdvancedStopEnergyAbsTol") ||
      parser.Has("AdvancedStopEnergyRelTol") ||
      parser.Has("AdvancedStopLambdaRelTol") ||
      parser.Has("AdvancedStopPatience") ||
      parser.Has("AdvancedStopMinSteps");

  bool enable_advanced_stop = false;
  if (has_advanced_stop_enabled_key && !advanced_stop_enabled) {
    // Explicit false wins over implicit auto-enable from tuning keys.
    enable_advanced_stop = false;
  } else {
    enable_advanced_stop = advanced_stop_enabled || has_advanced_stop_tuning_key;
  }
  if (!enable_advanced_stop) {
    return std::nullopt;
  }

  AdvancedStopOptions options;
  options.energy_abs_tol =
      parser.ParseDoubleOr("AdvancedStopEnergyAbsTol", options.energy_abs_tol);
  options.energy_rel_tol =
      parser.ParseDoubleOr("AdvancedStopEnergyRelTol", options.energy_rel_tol);
  options.lambda_rel_tol =
      parser.ParseDoubleOr("AdvancedStopLambdaRelTol", options.lambda_rel_tol);

  const int patience =
      parser.ParseIntOr("AdvancedStopPatience", static_cast<int>(options.patience));
  const int min_steps =
      parser.ParseIntOr("AdvancedStopMinSteps", static_cast<int>(options.min_steps));

  if (options.energy_abs_tol < 0.0) {
    throw std::invalid_argument("AdvancedStopEnergyAbsTol must be >= 0.");
  }
  if (options.energy_rel_tol < 0.0) {
    throw std::invalid_argument("AdvancedStopEnergyRelTol must be >= 0.");
  }
  if (options.lambda_rel_tol < 0.0) {
    throw std::invalid_argument("AdvancedStopLambdaRelTol must be >= 0.");
  }
  if (patience <= 0) {
    throw std::invalid_argument("AdvancedStopPatience must be > 0.");
  }
  if (min_steps <= 0) {
    throw std::invalid_argument("AdvancedStopMinSteps must be > 0.");
  }

  options.patience = static_cast<size_t>(patience);
  options.min_steps = static_cast<size_t>(min_steps);
  return options;
}

/**
 * @brief Common physical parameters for lattice models
 */
struct PhysicalParams : public qlmps::CaseParamsParserBasic {
  PhysicalParams(const char *f) : CaseParamsParserBasic(f) {
    Lx = ParseInt("Lx");
    Ly = ParseInt("Ly");
    J2 = ParseDouble("J2");
    RemoveCorner = ParseBoolOr("RemoveCorner", false);
    // Required: avoid ambiguous defaults in scientific runs.
    // Make users specify explicitly what they simulate.
    try {
      ModelType = ParseStr("ModelType");
    } catch (...) {
      throw std::invalid_argument(
          "Missing required key 'ModelType' in physics params. "
          "Example values: SquareHeisenberg, SquareXY, TriangleHeisenberg.");
    }
    // BoundaryCondition is optional, but must not silently fall back on invalid values.
    // If the key exists and parsing fails, throw to avoid accidental OBC simulations.
    if (this->Has("BoundaryCondition")) {
      BoundaryCondition = ParseBoundaryCondition(ParseStr("BoundaryCondition"));
    } else {
      BoundaryCondition = qlpeps::BoundaryCondition::Open;
    }
  }

  size_t Lx;          ///< Lattice size in x direction
  size_t Ly;          ///< Lattice size in y direction
  double J2;          ///< J1-J2 model parameter (J1 = 1.0 by default)
  bool RemoveCorner;  ///< Legacy compatibility key. Ignored by unified square/triangle drivers.
  std::string ModelType; ///< Physics model identifier (e.g., SquareHeisenberg, SquareXY, TriangleHeisenberg)
  qlpeps::BoundaryCondition BoundaryCondition; ///< Open or Periodic
};

/**
 * @brief Common numerical parameters for tensor network calculations
 */
struct NumericalParams : public qlmps::CaseParamsParserBasic {
  NumericalParams(const char *f) : CaseParamsParserBasic(f) {
    TruncErr = ParseDouble("TruncErr");
    Dmin = ParseInt("Dmin");
    Dmax = ParseInt("Dmax");
    ThreadNum = ParseInt("ThreadNum");
  }

  double TruncErr;    ///< Truncation error threshold
  size_t Dmin;        ///< Minimum bond dimension
  size_t Dmax;        ///< Maximum bond dimension
  size_t ThreadNum;   ///< Number of threads for tensor operations
};

/**
 * @brief Monte Carlo specific parameters
 */
struct MonteCarloNumericalParams : public qlmps::CaseParamsParserBasic {
  MonteCarloNumericalParams(const char *f) : CaseParamsParserBasic(f) {
    const auto values = qlpeps::config::ReadCaseParamsFile(f);
    MC_total_samples = qlpeps::config::ReadSize(values, "MC_total_samples");
    WarmUp = qlpeps::config::ReadSize(values, "WarmUp");
    MCLocalUpdateSweepsBetweenSample = qlpeps::config::ReadSize(values, "MCLocalUpdateSweepsBetweenSample");
    if (MC_total_samples == 0) throw std::invalid_argument("MC_total_samples must be positive.");
    MCRestrictU1 = ParseBoolOr("MCRestrictU1", true);
    initial_config_strategy = ParseInitialConfigStrategy(
        ParseStrOr("InitialConfigStrategy", "Random"));
    warm_up_policy = ParseWarmUpPolicy(ParseStrOr("WarmUpPolicy", "IfRandom"));
  }

  /**
   * @brief Build common sampling parameters after the application chooses its initial state.
   * @param loaded_from_disk Whether `config` was loaded; with `WarmUpPolicy=IfRandom` this skips `WarmUp`.
   */
  qlpeps::MonteCarloParams CreateMonteCarloParams(
      const qlpeps::Configuration &config, bool loaded_from_disk, const std::string &dump_path) const {
    const bool warmed_up = loaded_from_disk && warm_up_policy == WarmUpPolicy::kIfRandom;
    return qlpeps::config::ParseMonteCarloParams(
        {{"MC_total_samples", MC_total_samples}, {"WarmUp", WarmUp},
         {"MCLocalUpdateSweepsBetweenSample", MCLocalUpdateSweepsBetweenSample}},
        config, warmed_up, dump_path);
  }

  size_t MC_total_samples;                  ///< Total Monte Carlo samples across all MPI ranks
  size_t WarmUp;                           ///< Number of warm-up sweeps
  size_t MCLocalUpdateSweepsBetweenSample; ///< Sweeps between successive samples
  bool MCRestrictU1;                       ///< Whether MC sampler restricts U1 (true by default)
  InitialConfigStrategy initial_config_strategy; ///< Init strategy when configuration load fails
  WarmUpPolicy warm_up_policy;             ///< Whether loaded configurations also get `WarmUp` sweeps
};

/**
 * @brief Boundary MPS specific parameters
 */
struct BMPSParams : public qlmps::CaseParamsParserBasic {
  explicit BMPSParams(const char *f)
      : CaseParamsParserBasic(f), algorithm_values(qlpeps::config::ReadCaseParamsFile(f)) {
    // OBC requires Dbmps_max; PBC parameter files may omit all BMPS dimensions.
    Db_max = qlpeps::config::ReadSize(algorithm_values, "Dbmps_max", 0);
    Db_min = qlpeps::config::ReadSize(algorithm_values, "Dbmps_min", Db_max);
    MPSCompressScheme = ParseCompressMPSScheme(
        qlpeps::config::ReadString(algorithm_values, "MPSCompressScheme", "SVD"));
    TruncErr = qlpeps::config::ReadDouble(algorithm_values, "BMPSTruncErr", 0.0);
    ThreadNum = qlpeps::config::ReadSize(algorithm_values, "ThreadNum", 1);
    if (ThreadNum == 0) throw std::invalid_argument("ThreadNum must be positive.");
    if (Db_max > 0) (void) CreateTruncatePara();
  }

  qlpeps::config::Json algorithm_values;  ///< Original algorithm keys, including PBC settings.
  size_t Db_min;
  size_t Db_max;
  qlpeps::CompressMPSScheme MPSCompressScheme;
  double TruncErr;
  size_t ThreadNum;
  bool HasBMPSRequiredKeys() const { return Db_max > 0; }

  /** @brief Preserve the caller's truncation override and historical variational defaults. */
  qlpeps::BMPSTruncateParams<double> CreateTruncatePara(double trunc_err) const {
    auto values = algorithm_values;
    values["Dbmps_min"] = Db_min;
    values["Dbmps_max"] = Db_max;
    values["BMPSTruncErr"] = trunc_err;
    values["MPSCompressScheme"] = qlpeps::CompressMPSSchemeName(MPSCompressScheme);
    if (MPSCompressScheme == qlpeps::CompressMPSScheme::SVD_COMPRESS) {
      values.erase("BMPSConvergenceTol");
      values.erase("BMPSIterMax");
    }
    return qlpeps::config::ParseBMPSParams(values);
  }

  qlpeps::BMPSTruncateParams<double> CreateTruncatePara() const {
    return CreateTruncatePara(TruncErr);
  }
};

/// True in a build configured with -DU1SYM, whose tensors carry the U(1) S_z charge (QNT = U1QN, see qldouble.h).
inline constexpr bool kU1SymmetricBuild =
#ifdef U1SYM
    true;
#else
    false;
#endif

/**
 * @brief Opt-in row/column ("axis") autoregressive update of OBC sampling (VMC and measurement).
 *
 * Keys of the VMC and measurement algorithm files:
 * - `MCAxisUpdate` (JSON bool, default false). When true, every OBC Monte Carlo sweep runs the
 *   PEPS rejection-free `MCUpdateSquareAxisAutoregressiveOBC` (each row, then each column, is
 *   redrawn from its boundary-MPS window) followed by the usual local
 *   `MCUpdateSquareTNN3SiteExchangeOBC` sweep, composed by `qlpeps::MCUpdateSequence`.
 * - `MCAxisUpdateDmin` (non-negative integer, default 1): D_min of the slice MPS.
 * - `MCAxisUpdateDmax` (non-negative integer, default `Dbmps_max`): D_max of the slice MPS, chi_r.
 * - `MCAxisUpdateTruncErr` (finite number, default 0.0): truncation error of the slice MPS.
 *
 * The keys are always type-checked (qlpeps::config readers). They are validated only when
 * `MCAxisUpdate` is true; with `MCAxisUpdate` absent or false the drivers run exactly as before
 * (the local updater alone, same seeds, same logs). There is no Metropolis-Hastings key: the
 * PEPS axis update is rejection-free (its slice-MPS truncation bias vanishes when the slice MPS
 * is untruncated; scan `MCAxisUpdateDmax`).
 *
 * Members are named after their keys, as in MonteCarloNumericalParams.
 */
struct AxisUpdateParams {
  bool MCAxisUpdate = false;           ///< Run the axis update before the local sweep (OBC only).
  size_t MCAxisUpdateDmin = 1;         ///< Slice-MPS D_min.
  size_t MCAxisUpdateDmax = 0;         ///< Slice-MPS D_max (chi_r); `Dbmps_max` when the key is absent.
  double MCAxisUpdateTruncErr = 0.0;   ///< Slice-MPS truncation error.
  /// True when the file has no `MCAxisUpdateDmax` key, so that `MCAxisUpdateDmax` holds its
  /// default `Dbmps_max` (0 without `Dbmps_max`). Only the messages of Validate() read it.
  bool dmax_from_dbmps_max = false;

  /// Disabled: the drivers run the local updater alone.
  AxisUpdateParams() = default;

  /**
   * @brief Read the four keys from @p algorithm_file and, when `MCAxisUpdate` is true, validate them.
   *
   * @param algorithm_file VMC or measurement algorithm JSON (`CaseParams` object).
   * @param physics Physics parameters (boundary condition, lattice size).
   * @param mc Monte Carlo parameters (`MCRestrictU1`).
   * @param bmps BMPS parameters; `Dbmps_max` is the default of `MCAxisUpdateDmax`.
   * @param spin_inversion_projected True when `SpinInversionParity` is nonzero.
   * @param u1_symmetric_build True when the tensors carry the S_z charge (default: this build).
   * @throws std::invalid_argument for a key of the wrong JSON type, and when enabled for the
   *         conditions listed at Validate().
   */
  AxisUpdateParams(const char *algorithm_file,
                   const PhysicalParams &physics,
                   const MonteCarloNumericalParams &mc,
                   const BMPSParams &bmps,
                   bool spin_inversion_projected,
                   bool u1_symmetric_build = kU1SymmetricBuild) {
    const auto values = qlpeps::config::ReadCaseParamsFile(algorithm_file);
    MCAxisUpdate = qlpeps::config::ReadBool(values, "MCAxisUpdate", false);
    MCAxisUpdateDmin = qlpeps::config::ReadSize(values, "MCAxisUpdateDmin", size_t{1});
    MCAxisUpdateDmax = qlpeps::config::ReadSize(values, "MCAxisUpdateDmax", bmps.Db_max);
    dmax_from_dbmps_max = !values.contains("MCAxisUpdateDmax");
    MCAxisUpdateTruncErr = qlpeps::config::ReadDouble(values, "MCAxisUpdateTruncErr", 0.0);
    Validate(physics, mc.MCRestrictU1, spin_inversion_projected, u1_symmetric_build);
  }

  /**
   * @brief Smallest `MCAxisUpdateDmax` accepted when the sampling conserves S_z:
   *        floor(max(Lx, Ly) / 2) + 1.
   *
   * PEPS design docs/dev/design/algorithms/axis-autoregressive-sampling.md, section 5.4: for one
   * spin-1/2 count (or a U(1) spin-1/2 charge) a slice bond of a slice of length L carries at most
   * floor(L / 2) + 1 nonzero sector blocks, and every block keeps at least one value, so the
   * library requires D_max >= the block count of every bond. Rows have length Lx, columns Ly.
   */
  static size_t SectorBlockBound(const PhysicalParams &physics) {
    return std::max(physics.Lx, physics.Ly) / 2 + 1;
  }

  /**
   * @brief Check an enabled axis update; a no-op when `MCAxisUpdate` is false.
   *
   * @param physics Physics parameters (boundary condition, lattice size).
   * @param mc_restrict_u1 `MCRestrictU1`: with dense tensors it selects the N_up count table.
   * @param spin_inversion_projected True when `SpinInversionParity` is nonzero.
   * @param u1_symmetric_build True when the tensors carry the S_z charge.
   * @throws std::invalid_argument, naming the key, when enabled with:
   *         - a periodic boundary condition (the axis update is finite-OBC, BMPS only);
   *         - a spin-inversion projected state (its sample type has its own updater);
   *         - `MCAxisUpdateDmax` == 0 (also when it defaults to an absent `Dbmps_max`);
   *         - `MCAxisUpdateDmin` outside [1, `MCAxisUpdateDmax`];
   *         - `MCAxisUpdateTruncErr` outside [0, 1);
   *         - `MCAxisUpdateDmax` < SectorBlockBound() when the sampling conserves S_z
   *           (@p u1_symmetric_build or @p mc_restrict_u1).
   *         Messages about `MCAxisUpdateDmax` say whether it was set or took its default
   *         `Dbmps_max` (`dmax_from_dbmps_max`), and which key to change.
   */
  void Validate(const PhysicalParams &physics,
                bool mc_restrict_u1,
                bool spin_inversion_projected,
                bool u1_symmetric_build) const {
    if (!MCAxisUpdate) return;
    if (physics.BoundaryCondition != qlpeps::BoundaryCondition::Open) {
      throw std::invalid_argument(
          "MCAxisUpdate=true requires BoundaryCondition=Open: the axis update samples finite "
          "OBC states through boundary MPS only.");
    }
    if (spin_inversion_projected) {
      throw std::invalid_argument(
          "MCAxisUpdate=true is not supported with SpinInversionParity != 0: the spin-inversion "
          "projected sample has its own updater.");
    }
    // "MCAxisUpdateDmax = <value>", plus where the value came from when the key is absent.
    const std::string dmax_text =
        "MCAxisUpdateDmax = " + std::to_string(MCAxisUpdateDmax) +
        (dmax_from_dbmps_max ? " (the key is absent, so it takes its default Dbmps_max)" : "");
    if (MCAxisUpdateDmax == 0) {
      throw std::invalid_argument(
          "MCAxisUpdate=true requires MCAxisUpdateDmax > 0, got " + dmax_text + "." +
          (dmax_from_dbmps_max ? " Set MCAxisUpdateDmax, or Dbmps_max." : ""));
    }
    if (MCAxisUpdateDmin == 0 || MCAxisUpdateDmin > MCAxisUpdateDmax) {
      throw std::invalid_argument(
          "MCAxisUpdateDmin must satisfy 1 <= MCAxisUpdateDmin <= MCAxisUpdateDmax, got "
          "MCAxisUpdateDmin = " + std::to_string(MCAxisUpdateDmin) + " and " + dmax_text + ".");
    }
    if (!(MCAxisUpdateTruncErr >= 0.0 && MCAxisUpdateTruncErr < 1.0)) {
      throw std::invalid_argument("MCAxisUpdateTruncErr must be in [0, 1).");
    }
    const size_t bound = SectorBlockBound(physics);
    if ((u1_symmetric_build || mc_restrict_u1) && MCAxisUpdateDmax < bound) {
      throw std::invalid_argument(
          dmax_text + " is below floor(max(Lx, Ly) / 2) + 1 = " + std::to_string(bound) +
          ". When the sampling conserves S_z (U1SYM build or MCRestrictU1=true), a slice bond "
          "can carry that many S_z sector blocks, and every block keeps at least one value, so a "
          "smaller value can make the PEPS axis update throw during sampling (PEPS design "
          "docs/dev/design/algorithms/axis-autoregressive-sampling.md, section 5.4). Set "
          "MCAxisUpdateDmax to at least " + std::to_string(bound) +
          (dmax_from_dbmps_max ? ", or raise Dbmps_max, which supplies its default." : "."));
    }
  }
};

/**
 * @brief IO configuration for wavefunction and MC configuration paths
 */
struct IOParams {
  std::string wavefunction_base = "tps";
  std::string configuration_load_dir;
  std::string configuration_dump_dir;

  void Parse(qlmps::CaseParamsParserBasic &parser) {
    wavefunction_base = parser.ParseStrOr("WavefunctionBase", wavefunction_base);
    configuration_load_dir = parser.ParseStrOr("ConfigurationLoadDir", "");
    configuration_dump_dir = parser.ParseStrOr("ConfigurationDumpDir", "");
    if (configuration_load_dir.empty()) configuration_load_dir = wavefunction_base + "final";
    if (configuration_dump_dir.empty()) configuration_dump_dir = wavefunction_base + "final";
  }
};

/**
 * @brief Create initial MC configuration (or load from disk) for half-up/half-down U1 setup.
 *
 * Behavior:
 * - Always starts from a half-up/half-down random configuration.
 * - If load succeeds from configuration_load_dir/configuration{rank}, loaded config wins and warmed_up=true.
 * - If load fails, apply mc_params.initial_config_strategy:
 *   - Random: keep random config.
 *   - Neel: generate checkerboard state with random phase; requires even Lx*Ly.
 *   - ThreeSublatticePolarizedSeed: A sublattice all-up, B/C as close as possible
 *     to quarter-up under exact total Sz=0; requires even Lx*Ly.
 */
inline std::pair<qlpeps::Configuration, bool> InitOrLoadConfigWithStrategy(
    const PhysicalParams &physical_params,
    const MonteCarloNumericalParams &mc_params,
    const std::string &configuration_load_dir,
    int rank) {
  const size_t total_sites = physical_params.Lx * physical_params.Ly;
  const size_t spin_up_sites = total_sites / 2;
  qlpeps::OccupancyNum occupancy(2, 0);
  occupancy[1] = spin_up_sites;
  occupancy[0] = total_sites - spin_up_sites;
  qlpeps::Configuration config(physical_params.Ly, physical_params.Lx, occupancy);

  bool warmed_up = false;
  if (!configuration_load_dir.empty()) {
    warmed_up = config.Load(configuration_load_dir, static_cast<size_t>(rank));
  }
  if (warmed_up) {
    return {config, true};
  }

  if (mc_params.initial_config_strategy == InitialConfigStrategy::Neel) {
    if ((total_sites & 1ULL) != 0ULL) {
      throw std::invalid_argument(
          "InitialConfigStrategy=Neel requires even Lx*Ly when no configuration is loaded.");
    }
    const bool pbc_checkerboard_frustrated =
        (physical_params.BoundaryCondition == qlpeps::BoundaryCondition::Periodic) &&
        (((physical_params.Lx & 1ULL) != 0ULL) || ((physical_params.Ly & 1ULL) != 0ULL));
    if (pbc_checkerboard_frustrated) {
      std::cerr << "[warn][rank " << rank
                << "] InitialConfigStrategy=Neel with PBC and odd Lx or Ly cannot realize a "
                   "true checkerboard AFM on wrap bonds. Proceeding with the checkerboard seed "
                   "pattern anyway."
                << std::endl;
    }
    std::random_device rd;
    std::mt19937 rng(rd());
    std::uniform_int_distribution<int> phase_dist(0, 1);
    const size_t phase = static_cast<size_t>(phase_dist(rng));
    for (size_t row = 0; row < physical_params.Ly; ++row) {
      for (size_t col = 0; col < physical_params.Lx; ++col) {
        config({row, col}) = (row + col + phase) & 1ULL;
      }
    }
  }
  if (mc_params.initial_config_strategy == InitialConfigStrategy::ThreeSublatticePolarizedSeed) {
    if (physical_params.ModelType != "TriangleHeisenberg") {
      std::cerr << "[warn][rank " << rank
                << "] InitialConfigStrategy=ThreeSublatticePolarizedSeed is used with ModelType="
                << physical_params.ModelType
                << ". Proceeding with the same three-sublattice seed rule." << std::endl;
    }
    if ((total_sites & 1ULL) != 0ULL) {
      throw std::invalid_argument(
          "InitialConfigStrategy=ThreeSublatticePolarizedSeed requires even Lx*Ly when no configuration is loaded.");
    }

    auto sublattice_index = [](size_t row, size_t col) -> size_t {
      return ((row % 3ULL) + 3ULL - (col % 3ULL)) % 3ULL;
    };

    std::vector<std::pair<size_t, size_t>> sub_a_sites;
    std::vector<std::pair<size_t, size_t>> sub_b_sites;
    std::vector<std::pair<size_t, size_t>> sub_c_sites;
    sub_a_sites.reserve(total_sites / 3ULL + 2ULL);
    sub_b_sites.reserve(total_sites / 3ULL + 2ULL);
    sub_c_sites.reserve(total_sites / 3ULL + 2ULL);
    for (size_t row = 0; row < physical_params.Ly; ++row) {
      for (size_t col = 0; col < physical_params.Lx; ++col) {
        const size_t sublattice = sublattice_index(row, col);
        if (sublattice == 0ULL) {
          sub_a_sites.emplace_back(row, col);
        } else if (sublattice == 1ULL) {
          sub_b_sites.emplace_back(row, col);
        } else {
          sub_c_sites.emplace_back(row, col);
        }
      }
    }

    const size_t target_up = total_sites / 2ULL;
    const size_t up_a = sub_a_sites.size();
    const long long remain_ll = static_cast<long long>(target_up) - static_cast<long long>(up_a);
    if (remain_ll < 0 ||
        remain_ll > static_cast<long long>(sub_b_sites.size() + sub_c_sites.size())) {
      std::cerr << "[warn][rank " << rank
                << "] ThreeSublatticePolarizedSeed is infeasible on this lattice; falling back to Random."
                << std::endl;
      return {config, false};
    }

    const size_t remain = static_cast<size_t>(remain_ll);
    const size_t min_up_b = (remain > sub_c_sites.size()) ? (remain - sub_c_sites.size()) : 0ULL;
    const size_t max_up_b = std::min(sub_b_sites.size(), remain);
    if (min_up_b > max_up_b) {
      std::cerr << "[warn][rank " << rank
                << "] ThreeSublatticePolarizedSeed integer assignment failed; falling back to Random."
                << std::endl;
      return {config, false};
    }

    const double ideal_up_b = static_cast<double>(sub_b_sites.size()) * 0.25;
    const double ideal_up_c = static_cast<double>(sub_c_sites.size()) * 0.25;
    double best_cost = std::numeric_limits<double>::infinity();
    size_t best_up_b = min_up_b;
    size_t best_up_c = remain - best_up_b;
    for (size_t up_b = min_up_b; up_b <= max_up_b; ++up_b) {
      const size_t up_c = remain - up_b;
      const double diff_b = static_cast<double>(up_b) - ideal_up_b;
      const double diff_c = static_cast<double>(up_c) - ideal_up_c;
      const double cost = diff_b * diff_b + diff_c * diff_c;
      if (cost < best_cost) {
        best_cost = cost;
        best_up_b = up_b;
        best_up_c = up_c;
      }
    }

    for (size_t row = 0; row < physical_params.Ly; ++row) {
      for (size_t col = 0; col < physical_params.Lx; ++col) {
        config({row, col}) = 0ULL;
      }
    }
    for (const auto &[row, col] : sub_a_sites) {
      config({row, col}) = 1ULL;
    }

    std::random_device rd;
    std::mt19937 rng(rd());
    auto assign_random_up = [&](std::vector<std::pair<size_t, size_t>> &sites, size_t up_count) {
      std::shuffle(sites.begin(), sites.end(), rng);
      for (size_t i = 0; i < up_count; ++i) {
        const auto &[row, col] = sites[i];
        config({row, col}) = 1ULL;
      }
    };
    assign_random_up(sub_b_sites, best_up_b);
    assign_random_up(sub_c_sites, best_up_c);
  }
  return {config, false};
}

/** @brief Keep the application's required PBC keys while using common algorithm validation. */
inline qlpeps::ContractorParams CreateContractorParams(
    qlpeps::BoundaryCondition bc, const BMPSParams &bmps,
    const qlpeps::config::Json &algorithm_values) {
  if (bc == qlpeps::BoundaryCondition::Periodic) {
    if (ReadPBCContractorKind(algorithm_values) == PBCContractorKind::HOTRG) {
      return qlpeps::ContractorParams(qlpeps::config::ParseHOTRGParams(algorithm_values));
    }
    return qlpeps::ContractorParams(qlpeps::config::ParseTRGParams(algorithm_values));
  }
  if (!bmps.HasBMPSRequiredKeys()) {
    throw std::invalid_argument(
        "OBC requested but BMPS params are missing in algorithm JSON. "
        "Require: Dbmps_max (Dbmps_min optional; MPSCompressScheme optional, default=SVD).");
  }
  return qlpeps::ContractorParams(bmps.CreateTruncatePara());
}

/**
 * @brief Parameters for Simple Update (imaginary time evolution)
 */
struct SimpleUpdateParams : public qlmps::CaseParamsParserBasic {
  using AdvancedStopOptions = heisenberg_params::AdvancedStopOptions;

  /**
   * @brief Optional multi-stage tau schedule configuration.
   *
   * Semantics:
   * - Stages run in listed order on the same evolving PEPS state.
   * - Each stage uses one tau and one step cap.
   * - If step_caps is omitted in input, all stages inherit global @ref Step.
   */
  struct TauScheduleOptions {
    std::vector<double> taus;       ///< Stage taus in execution order.
    std::vector<size_t> step_caps;  ///< Per-stage step caps.
    bool require_converged = true;  ///< Mark stage failed when summary.converged is false.
    bool dump_each_stage = false;   ///< Whether to dump stage snapshots under dump_dir.
    std::string dump_dir = "tau_schedule";  ///< Driver-owned output directory.
    bool abort_on_stage_failure = true;     ///< Abort schedule on first failed stage.
  };

  PhysicalParams physical_params;
  NumericalParams numerical_params;
  double Tau;    ///< Time step for imaginary time evolution
  size_t Step;   ///< Number of simple update steps
  std::optional<AdvancedStopOptions> advanced_stop;  ///< Advanced stop config; absent means fixed-step mode.
  std::optional<TauScheduleOptions> tau_schedule;    ///< Optional tau schedule; absent means legacy single-stage mode.

  SimpleUpdateParams(const char *physics_file, const char *algorithm_file)
      : qlmps::CaseParamsParserBasic(algorithm_file),
        physical_params(physics_file),
        numerical_params(algorithm_file) {
    Tau = ParseDouble("Tau");
    const int parsed_step = ParseInt("Step");
    Step = static_cast<size_t>(parsed_step);
    advanced_stop = ParseAdvancedStopOptions(*this);

    const bool tau_schedule_enabled = ParseBoolOr("TauScheduleEnabled", false);
    if (tau_schedule_enabled) {
      TauScheduleOptions options;
      if (!this->Has("TauScheduleTaus")) {
        throw std::invalid_argument(
            "TauScheduleEnabled=true requires key TauScheduleTaus.");
      }
      options.taus = ParsePositiveDoubleCsv(ParseStr("TauScheduleTaus"), "TauScheduleTaus");
      if (options.taus.empty()) {
        throw std::invalid_argument(
            "TauScheduleEnabled=true requires non-empty TauScheduleTaus.");
      }

      if (this->Has("TauScheduleStepCaps")) {
        options.step_caps = ParsePositiveSizeTCsv(
            ParseStr("TauScheduleStepCaps"),
            "TauScheduleStepCaps");
        if (options.step_caps.size() != options.taus.size()) {
          throw std::invalid_argument(
              "TauScheduleStepCaps count must match TauScheduleTaus count.");
        }
      } else {
        if (parsed_step <= 0) {
          throw std::invalid_argument(
              "Step must be > 0 when TauScheduleEnabled=true and TauScheduleStepCaps is omitted.");
        }
        options.step_caps.assign(options.taus.size(), static_cast<size_t>(parsed_step));
      }

      options.require_converged = ParseBoolOr("TauScheduleRequireConverged", true);
      if (options.require_converged && !advanced_stop.has_value()) {
        throw std::invalid_argument(
            "TauScheduleRequireConverged=true requires advanced stop to be enabled. "
            "Set AdvancedStopEnabled=true (or provide AdvancedStop* keys), "
            "or set TauScheduleRequireConverged=false.");
      }
      options.dump_each_stage = ParseBoolOr("TauScheduleDumpEachStage", false);
      options.dump_dir = TrimAsciiWhitespace(ParseStrOr("TauScheduleDumpDir", "tau_schedule"));
      if (options.dump_dir.empty()) {
        throw std::invalid_argument("TauScheduleDumpDir must not be empty.");
      }
      options.abort_on_stage_failure = ParseBoolOr("TauScheduleAbortOnStageFailure", true);
      tau_schedule = options;
    }
  }

  /**
   * @brief Build qlpeps simple-update parameters from parsed driver inputs.
   */
  qlpeps::SimpleUpdateParams CreateSimpleUpdateParams() const {
    return CreateSimpleUpdateParamsForStage(Tau, Step);
  }

  /**
   * @brief Build per-stage qlpeps simple-update parameters for tau-schedule mode.
   */
  qlpeps::SimpleUpdateParams CreateSimpleUpdateParamsForStage(
      double tau,
      size_t step_cap) const {
    if (!advanced_stop.has_value()) {
      return qlpeps::SimpleUpdateParams(
          step_cap,
          tau,
          numerical_params.Dmin,
          numerical_params.Dmax,
          numerical_params.TruncErr);
    }
    const auto &cfg = advanced_stop.value();
    return qlpeps::SimpleUpdateParams::Advanced(
        step_cap,
        tau,
        numerical_params.Dmin,
        numerical_params.Dmax,
        numerical_params.TruncErr,
        cfg.energy_abs_tol,
        cfg.energy_rel_tol,
        cfg.lambda_rel_tol,
        cfg.patience,
        cfg.min_steps);
  }
};

/**
 * @brief Parameters for Loop Update (square Heisenberg NN only in this driver).
 *
 * Constraints for this first-phase driver:
 * - ModelType must be `SquareHeisenberg`.
 * - J2 must be 0 (nearest-neighbor only).
 */
struct LoopUpdateParams : public qlmps::CaseParamsParserBasic {
  using AdvancedStopOptions = heisenberg_params::AdvancedStopOptions;

  /**
   * @brief Optional loop-update truncation controls.
   *
   * These keys are optional; defaults are chosen to match current legacy usage.
   */
  struct LoopTruncationOptions {
    double arnoldi_tol = 1e-10;
    size_t arnoldi_max_iter = 200;
    double loop_inv_tol = 1e-8;
    double fet_tolerance = 1e-12;
    size_t fet_max_iter = 30;
    size_t cg_max_iter = 100;
    double cg_tol = 1e-5;  ///< Relative tolerance in norm-space (upstream default: 1e-4).
    size_t cg_residue_restart = 20;
  };

  PhysicalParams physical_params;
  NumericalParams numerical_params;
  double Tau;    ///< Imaginary-time step length.
  size_t Step;   ///< Loop-update sweep cap.
  std::optional<AdvancedStopOptions> advanced_stop;  ///< Optional advanced stop config.
  LoopTruncationOptions truncation;

  LoopUpdateParams(const char *physics_file, const char *algorithm_file)
      : qlmps::CaseParamsParserBasic(algorithm_file),
        physical_params(physics_file),
        numerical_params(algorithm_file) {
    Tau = ParseDouble("Tau");
    if (Tau <= 0.0) {
      throw std::invalid_argument("Tau must be > 0 for loop_update.");
    }
    const int parsed_step = ParseInt("Step");
    if (parsed_step <= 0) {
      throw std::invalid_argument("Step must be > 0 for loop_update.");
    }
    Step = static_cast<size_t>(parsed_step);

    advanced_stop = ParseAdvancedStopOptions(*this);

    truncation.arnoldi_tol = ParseDoubleOr("ArnoldiTol", truncation.arnoldi_tol);
    truncation.loop_inv_tol = ParseDoubleOr("LoopInvTol", truncation.loop_inv_tol);
    truncation.fet_tolerance = ParseDoubleOr("FETTolerance", truncation.fet_tolerance);
    truncation.cg_tol = ParseCGRelativeTolerance(*this, truncation.cg_tol);

    const int arnoldi_max_iter = ParseIntOr(
        "ArnoldiMaxIter",
        static_cast<int>(truncation.arnoldi_max_iter));
    const int fet_max_iter = ParseIntOr(
        "FETMaxIter",
        static_cast<int>(truncation.fet_max_iter));
    const int cg_max_iter = ParseIntOr(
        "CGMaxIter",
        static_cast<int>(truncation.cg_max_iter));
    {
      const std::string key = ResolveKeyAlias(
          *this, "CGResidualRecomputeInterval", "CGResidueRestart");
      const int val = ParseIntOr(
          key, static_cast<int>(truncation.cg_residue_restart));
      if (val <= 0) {
        throw std::invalid_argument("CGResidualRecomputeInterval must be > 0.");
      }
      truncation.cg_residue_restart = static_cast<size_t>(val);
    }

    if (truncation.arnoldi_tol <= 0.0) {
      throw std::invalid_argument("ArnoldiTol must be > 0.");
    }
    if (truncation.loop_inv_tol <= 0.0) {
      throw std::invalid_argument("LoopInvTol must be > 0.");
    }
    if (truncation.fet_tolerance <= 0.0) {
      throw std::invalid_argument("FETTolerance must be > 0.");
    }
    if (truncation.cg_tol <= 0.0) {
      throw std::invalid_argument("CGRelativeTolerance must be > 0.");
    }
    if (arnoldi_max_iter <= 0) {
      throw std::invalid_argument("ArnoldiMaxIter must be > 0.");
    }
    if (fet_max_iter <= 0) {
      throw std::invalid_argument("FETMaxIter must be > 0.");
    }
    if (cg_max_iter <= 0) {
      throw std::invalid_argument("CGMaxIter must be > 0.");
    }

    truncation.arnoldi_max_iter = static_cast<size_t>(arnoldi_max_iter);
    truncation.fet_max_iter = static_cast<size_t>(fet_max_iter);
    truncation.cg_max_iter = static_cast<size_t>(cg_max_iter);

    if (physical_params.ModelType != "SquareHeisenberg") {
      throw std::invalid_argument(
          "loop_update currently supports only ModelType=SquareHeisenberg.");
    }
    constexpr double kJ2Tolerance = 1e-15;
    if (std::abs(physical_params.J2) > kJ2Tolerance) {
      throw std::invalid_argument(
          "loop_update currently supports nearest-neighbor Heisenberg only: require J2=0.");
    }
  }

  /**
   * @brief Build qlpeps loop-update truncation parameters.
   */
  qlpeps::LoopUpdateTruncateParams CreateLoopUpdateTruncateParams() const {
    qlpeps::ArnoldiParams arnoldi_params(
        truncation.arnoldi_tol,
        truncation.arnoldi_max_iter);
    qlpeps::ConjugateGradientParams cg_params{
        .max_iter = truncation.cg_max_iter,
        .relative_tolerance = truncation.cg_tol,
        .residual_recompute_interval = static_cast<int>(truncation.cg_residue_restart)
    };
    qlpeps::FullEnvironmentTruncateParams fet_params(
        numerical_params.Dmin,
        numerical_params.Dmax,
        numerical_params.TruncErr,
        truncation.fet_tolerance,
        truncation.fet_max_iter,
        cg_params);
    return qlpeps::LoopUpdateTruncateParams(
        arnoldi_params,
        truncation.loop_inv_tol,
        fet_params);
  }

  /**
   * @brief Build qlpeps loop-update driver parameters.
   */
  qlpeps::LoopUpdateParams CreateLoopUpdateParams() const {
    const auto trunc_params = CreateLoopUpdateTruncateParams();
    if (!advanced_stop.has_value()) {
      return qlpeps::LoopUpdateParams(trunc_params, Step, Tau);
    }
    const auto &cfg = advanced_stop.value();
    return qlpeps::LoopUpdateParams::Advanced(
        trunc_params,
        Step,
        Tau,
        cfg.energy_abs_tol,
        cfg.energy_rel_tol,
        cfg.lambda_rel_tol,
        cfg.patience,
        cfg.min_steps);
  }
};

} // namespace heisenberg_params

#endif //HEISENBERGVMCPEPS_COMMON_PARAMS_H
