// SPDX-License-Identifier: LGPL-3.0-only

// Monte Carlo measurement entry (backend-consistent dispatch).
// - Prefer SplitIndexTPS from tpsfinal/; fallback to splitting TPS.

#include "qlpeps/qlpeps.h"
#include "./qldouble.h"
#include "enhanced_measure_params_parser.h"
#include "model_updater_factory.h"
#include "qlpeps/vmc_basic/spin_inversion_metadata.h"
#include "qlpeps/vmc_basic/point_group_metadata.h"

using namespace qlpeps;

int main(int argc, char **argv) {
  MPI_Init(nullptr, nullptr);
  MPI_Comm comm = MPI_COMM_WORLD;
  int rank, mpi_size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &mpi_size);
  if (argc != 3) {
    if (rank == 0) std::cout << "Usage: " << argv[0] << " <physics_params.json> <measure_algorithm_params.json>" << std::endl;
    MPI_Finalize();
    return -1;
  }

  EnhancedMCMeasureParams params(argv[1], argv[2]);
  RequireSpinInversionMetadataCollectively(
      params.io_params.wavefunction_base + "final",
      MakeSpinInversionMetadata(params.point_group_projection.spin_inversion_parity), comm);
  RequirePointGroupMetadataCollectively(
      params.io_params.wavefunction_base + "final", params.point_group_projection.group == "None"
          ? std::nullopt : std::optional(params.point_group_projection), comm);

  qlten::hp_numeric::SetTensorManipulationThreads(params.bmps_params.ThreadNum);

  // Build MC measurement params (new API)
  auto [init_config, warmed_up] = heisenberg_params::InitOrLoadConfigWithStrategy(
      params.physical_params,
      params.mc_params,
      params.io_params.configuration_load_dir,
      rank);

  auto mc_params_obj = params.mc_params.CreateMonteCarloParams(
      init_config, warmed_up, params.io_params.configuration_dump_dir);
  if (heisenberg_params::HasProjection(params.point_group_projection)) {
    mc_params_obj.point_group_projection = params.point_group_projection;
    mc_params_obj.assume_initial_config_thermalized = false;
  }
  ContractorParams contractor_params_obj(params.CreateContractorParams());
  MCMeasurementParams measurement_params(mc_params_obj, contractor_params_obj, "./");

  // TODO(MCRestrictU1): the local updaters ignore MCRestrictU1 (they always conserve S_z); only
  // the opt-in axis update (MCAxisUpdate=true, OBC) honours it, through its N_up count table on
  // dense tensors.
  LogSamplerChoice<QNT>(params.mc_params, params.axis_update_params, rank);

  // Load SplitIndexTPS from tpsfinal/ if exists; otherwise split from TPS
  SplitIndexTPS<TenElemT, QNT> sitps;
  const std::string tps_final_dir = params.io_params.wavefunction_base + "final";
  if (qlmps::IsPathExist(tps_final_dir)) {
    if (rank == 0) std::cout << "Loading SplitIndexTPS from: " << tps_final_dir << std::endl;
    sitps = SplitIndexTPS<TenElemT, QNT>(params.physical_params.Ly, params.physical_params.Lx,
                                         params.physical_params.BoundaryCondition);
    RequireCollectivelyValid(sitps.Load(tps_final_dir), comm,
        "Failed to load SplitIndexTPS. All tensor files must exist and match this executable's scalar type; "
        "RealCode=OFF requires complex tensors and does not convert a real checkpoint.");
    if (sitps.GetBoundaryCondition() != params.physical_params.BoundaryCondition) {
      if (rank == 0) {
        std::cerr << "ERROR: BoundaryCondition mismatch between physics_params.json and loaded SplitIndexTPS.\n"
                  << "  physics BoundaryCondition = "
                  << ((params.physical_params.BoundaryCondition == qlpeps::BoundaryCondition::Periodic) ? "Periodic" : "Open")
                  << "\n  SITPS BoundaryCondition   = "
                  << ((sitps.GetBoundaryCondition() == qlpeps::BoundaryCondition::Periodic) ? "Periodic" : "Open")
                  << "\nPlease regenerate tpsfinal/ with the correct boundary condition." << std::endl;
      }
      MPI_Finalize();
      return -3;
    }
  } else {
    if (rank == 0) std::cout << "SplitIndexTPS not found. Loading TPS and splitting indices..." << std::endl;
    TPS<TenElemT, QNT> tps(params.physical_params.Ly, params.physical_params.Lx,
                               params.physical_params.BoundaryCondition);
    if (!tps.Load()) {
      if (rank == 0) std::cerr << "ERROR: Failed to load TPS from current directory." << std::endl;
      MPI_Finalize();
      return -2;
    }
    // Prefer modern conversion helper if available
    sitps = qlpeps::ToSplitIndexTPS(tps);
    if (sitps.GetBoundaryCondition() != params.physical_params.BoundaryCondition) {
      if (rank == 0) {
        std::cerr << "ERROR: BoundaryCondition mismatch after TPS->SITPS conversion.\n"
                  << "  physics BoundaryCondition = "
                  << ((params.physical_params.BoundaryCondition == qlpeps::BoundaryCondition::Periodic) ? "Periodic" : "Open")
                  << "\n  SITPS BoundaryCondition   = "
                  << ((sitps.GetBoundaryCondition() == qlpeps::BoundaryCondition::Periodic) ? "Periodic" : "Open")
                  << "\nIf you want PBC, generate TPS/SITPS with PBC and TRG or HOTRG params." << std::endl;
      }
      MPI_Finalize();
      return -3;
    }
  }

  // Dispatch by model (same policy as VMC)
  RunMeasureByModel<TenElemT, QNT>(params.physical_params, params.axis_update_params,
                                   params.spin_correlation_params, params.mc_params,
                                   measurement_params, sitps, comm);

  MPI_Finalize();
  return 0;
}
