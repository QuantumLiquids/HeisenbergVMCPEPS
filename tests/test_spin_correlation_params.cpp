// SPDX-License-Identifier: LGPL-3.0-only
//
// Regression for the opt-in reference-site spin correlation keys (SpinCorrelationScope,
// SpinCorrelationReferenceY, SpinCorrelationReferenceX): parsing in the measurement parser,
// validation, and the solver setting they apply.
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>
#include "../src/enhanced_measure_params_parser.h"
#include "../src/model_updater_factory.h"

namespace spin_correlation_params_test {

using qlpeps::config::Json;
using qlpeps::ReferenceCorrelationScope;

void Check(bool ok, const char *expression, int line) {
  if (!ok) {
    throw std::runtime_error("test_spin_correlation_params.cpp:" + std::to_string(line) +
                             ": check failed: " + expression);
  }
}
#define CHECK(condition) Check((condition), #condition, __LINE__)

/// Message of the std::invalid_argument @p f throws; empty when it throws nothing.
template<typename F>
std::string InvalidArgumentMessage(F &&f) {
  try {
    f();
  } catch (const std::invalid_argument &error) {
    return error.what();
  }
  return "";
}

/// Temporary physics/algorithm JSON files, removed with their directory.
class TempFiles {
 public:
  TempFiles()
      : dir_(std::filesystem::temp_directory_path() /
             ("spin-correlation-params-" +
              std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))) {
    std::filesystem::create_directories(dir_);
  }
  ~TempFiles() {
    std::error_code ignored;
    std::filesystem::remove_all(dir_, ignored);
  }
  TempFiles(const TempFiles &) = delete;
  TempFiles &operator=(const TempFiles &) = delete;

  std::string Write(const std::string &name, const Json &case_params) const {
    const auto path = dir_ / name;
    std::ofstream out(path);
    out << Json{{"CaseParams", case_params}};
    out.close();
    return path.string();
  }

 private:
  std::filesystem::path dir_;
};

Json Physics(const std::string &boundary, const std::string &model = "SquareHeisenberg") {
  return Json{{"Lx", 4}, {"Ly", 6}, {"J2", 0.0}, {"ModelType", model}, {"BoundaryCondition", boundary}};
}

Json Algorithm(const Json &extra = Json::object()) {
  Json values{{"MC_total_samples", 8}, {"WarmUp", 0}, {"MCLocalUpdateSweepsBetweenSample", 1},
              {"Dbmps_max", 8}};
  for (const auto &[key, value] : extra.items()) values[key] = value;
  return values;
}

EnhancedMCMeasureParams Parse(const TempFiles &files, const Json &physics, const Json &algorithm) {
  const auto physics_file = files.Write("physics.json", physics);
  const auto algorithm_file = files.Write("algorithm.json", algorithm);
  return EnhancedMCMeasureParams(physics_file.c_str(), algorithm_file.c_str());
}

void TestDefaultIsOff(const TempFiles &files) {
  for (const char *boundary : {"Open", "Periodic"}) {
    const auto params = Parse(files, Physics(boundary), Algorithm());
    CHECK(!params.spin_correlation_params.Enabled());
    qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC solver(0.0);
    params.spin_correlation_params.ApplyTo(solver);
    CHECK(solver.GetReferenceCorrelationScope() == ReferenceCorrelationScope::kNone);
  }
}

void TestScopesApplyToTheSolver(const TempFiles &files) {
  const auto row = Parse(files, Physics("Periodic"),
                         Algorithm({{"SpinCorrelationScope", "SameRow"},
                                    {"SpinCorrelationReferenceY", 3}, {"SpinCorrelationReferenceX", 1}}));
  qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC solver(0.0);
  row.spin_correlation_params.ApplyTo(solver);
  CHECK(solver.GetReferenceCorrelationScope() == ReferenceCorrelationScope::kSameRow);
  CHECK((solver.GetReferenceCorrelationSite() == qlpeps::SiteIdx{3, 1}));

  const auto all = Parse(files, Physics("Periodic", "SquareXY"), Algorithm({{"SpinCorrelationScope", "AllSites"}}));
  all.spin_correlation_params.ApplyTo(solver);
  CHECK(solver.GetReferenceCorrelationScope() == ReferenceCorrelationScope::kAllSites);
  CHECK((solver.GetReferenceCorrelationSite() == qlpeps::SiteIdx{0, 0}));

  // The averaged scope has no reference site, so its reference keys are not validated.
  const auto averaged = Parse(files, Physics("Periodic"),
                              Algorithm({{"SpinCorrelationScope", "SameRowAveraged"},
                                         {"SpinCorrelationReferenceY", 99}}));
  CHECK(averaged.spin_correlation_params.Enabled());
  CHECK(!averaged.spin_correlation_params.UsesReferenceSite());
  averaged.spin_correlation_params.ApplyTo(solver);
  CHECK(solver.GetReferenceCorrelationScope() == ReferenceCorrelationScope::kSameRowAveraged);
}

void TestInvalidSettingsThrow(const TempFiles &files) {
  auto message = [&](const Json &physics, const Json &extra) {
    return InvalidArgumentMessage([&] { Parse(files, physics, Algorithm(extra)); });
  };
  CHECK(message(Physics("Periodic"), {{"SpinCorrelationScope", "Row"}}).find("SpinCorrelationScope") !=
        std::string::npos);
  CHECK(message(Physics("Open"), {{"SpinCorrelationScope", "SameRow"}}).find("Periodic") != std::string::npos);
  CHECK(message(Physics("Open"), {{"SpinCorrelationScope", "SameRowAveraged"}}).find("Periodic") !=
        std::string::npos);
  CHECK(message(Physics("Periodic"), {{"SpinCorrelationScope", "AllSites"}, {"SpinCorrelationReferenceY", 6}})
            .find("SpinCorrelationReferenceY") != std::string::npos);
  CHECK(message(Physics("Periodic"), {{"SpinCorrelationScope", "AllSites"}, {"SpinCorrelationReferenceX", 4}})
            .find("SpinCorrelationReferenceX") != std::string::npos);
  CHECK(message(Physics("Periodic"), {{"SpinCorrelationScope", 1}}).find("SpinCorrelationScope") !=
        std::string::npos);
  // Disabled keys are not validated against the lattice.
  CHECK(message(Physics("Open"), {{"SpinCorrelationReferenceY", 99}}).empty());
}

void TestStructureFactorAndEnergySwitch(const TempFiles &files) {
  const Json hotrg{{"PBCContractor", "HOTRG"}, {"HOTRGDmin", 1}, {"HOTRGDmax", 8}, {"HOTRGTruncErr", 0.0}};
  auto with = [&](Json extra) {
    for (const auto &[key, value] : hotrg.items()) extra[key] = value;
    return extra;
  };
  const auto params = Parse(files, Physics("Periodic"),
                            Algorithm(with({{"StructureFactorMomenta", {{2, 3}, {0, 0}}}, {"MeasureEnergy", false}})));
  CHECK(!params.spin_correlation_params.Enabled());
  CHECK(params.spin_correlation_params.NeedsPeriodicSolver());
  qlpeps::SquareSpinOneHalfJ1J2XXZModelPBC solver(0.0);
  CHECK(solver.GetEnergyMeasurement());
  params.spin_correlation_params.ApplyTo(solver);
  CHECK(!solver.GetEnergyMeasurement());
  CHECK(solver.GetStructureFactorMomenta().size() == 2);
  CHECK(solver.GetStructureFactorMomenta()[0].nx == 2 && solver.GetStructureFactorMomenta()[0].ny == 3);

  auto message = [&](const Json &physics, const Json &extra) {
    return InvalidArgumentMessage([&] { Parse(files, physics, Algorithm(extra)); });
  };
  // TRG (the default backend) provides the pair-replacement sum as well.
  CHECK(message(Physics("Periodic"), {{"StructureFactorMomenta", {{2, 3}}}}).empty());
  CHECK(message(Physics("Periodic"), with({{"StructureFactorMomenta", {{4, 0}}}})).find("nx < Lx") !=
        std::string::npos);
  CHECK(message(Physics("Periodic"), with({{"StructureFactorMomenta", {{1, -1}}}})).find("StructureFactorMomenta") !=
        std::string::npos);
  CHECK(message(Physics("Periodic"), with({{"StructureFactorMomenta", 3}})).find("StructureFactorMomenta") !=
        std::string::npos);
  CHECK(message(Physics("Open"), {{"MeasureEnergy", false}}).find("Periodic") != std::string::npos);
  CHECK(message(Physics("Periodic"), {{"MeasureEnergy", false}}).empty());
}

}  // namespace spin_correlation_params_test

int main() {
  using namespace spin_correlation_params_test;
  try {
    const TempFiles files;
    TestDefaultIsOff(files);
    TestScopesApplyToTheSolver(files);
    TestInvalidSettingsThrow(files);
    TestStructureFactorAndEnergySwitch(files);
  } catch (const std::exception &error) {
    std::cerr << error.what() << std::endl;
    return 1;
  }
  std::cout << "test_spin_correlation_params: all checks passed" << std::endl;
  return 0;
}
