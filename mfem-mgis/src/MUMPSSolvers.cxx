/*!
 * \file   src/MUMPSSolvers.cxx
 * \brief  This file implements the module of the direct solver of MUMPS
 * (see `LinearSolverModules.hxx`), and the MUMPS solver which reuses its
 * analysis for the matrices of the same pattern
 * \date   12/10/2026
 */

#include "MUMPSSolvers.hxx"

#if defined(MFEM_USE_MPI) && defined(MFEM_MGIS_HAVE_MUMPS)

#include <array>
#include <utility>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>
#include <algorithm>
#include "mfem/fem/pfespace.hpp"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "LinearSolverModules.hxx"

namespace mfem_mgis::internals {

  MUMPSSolverReusingAnalysis::MUMPSSolverReusingAnalysis(const MPI_Comm c)
      : mfem::MUMPSSolver(c), communicator(c) {}

  void MUMPSSolverReusingAnalysis::SetOperator(const mfem::Operator& op) {
    const auto* const A = dynamic_cast<const mfem::HypreParMatrix*>(&op);
    if (A == nullptr) {
      // error reported by MFEM
      mfem::MUMPSSolver::SetOperator(op);
      return;
    }
    const auto same =
        this->pattern.isSameOnAllProcesses(*A, this->communicator);
    this->SetReorderingReuse(same);
    // the pattern is forgotten until the factorization succeeds: if it
    // fails by an exception, the next matrix is analysed again
    auto previous = std::exchange(this->pattern, HypreMatrixPatternRecord{});
    mfem::MUMPSSolver::SetOperator(op);
    if (same) {
      this->pattern = std::move(previous);
      return;
    }
    ++(this->number_of_analyses);
    this->pattern.record(*A);
  }  // end of SetOperator

  size_type MUMPSSolverReusingAnalysis::getNumberOfAnalyses() const noexcept {
    return this->number_of_analyses;
  }  // end of getNumberOfAnalyses

  /*!
   * \brief warn, on the main process, if MUMPS is used with several processes
   * and several OpenMP threads
   * \param[in, out] ctx: execution context
   * \param[in] comm: communicator
   */
  static void warnAboutMUMPSOversubscription(Context& ctx,
                                             const MPI_Comm comm) {
    const auto nb_mpi_processes = getMPISize(comm);
    const auto is_main_process = isMPIMainProcess(comm);
    const char* const omp_num_threads = std::getenv("OMP_NUM_THREADS");
    if ((omp_num_threads == nullptr) || (nb_mpi_processes <= 1) ||
        (!is_main_process)) {
      return;
    }
    char* end = nullptr;
    const long nb_omp_threads = std::strtol(omp_num_threads, &end, 10);
    if ((end != omp_num_threads) && (nb_omp_threads > 1)) {
      ctx.warning("The MUMPS solver is used with ", nb_mpi_processes,
                  " MPI processes and OMP_NUM_THREADS=", nb_omp_threads,
                  ". Using the MUMPS solver with more than one MPI "
                  "process and OMP_NUM_THREADS greater than 1 may lead "
                  "to an oversubscription of the computational "
                  "resources. Consider setting OMP_NUM_THREADS to 1.");
    }
  }  // end of warnAboutMUMPSOversubscription

  //! \return the options of the MUMPS solver
  [[nodiscard]] static std::vector<std::string> getMUMPSSolverOptions() {
    using Problem = AbstractNonLinearEvolutionProblem;
    return {"Symmetric",     "PositiveDefinite",
            "ReuseAnalysis", "ReorderingStrategy",
            "BLRTolerance",  Problem::SolverVerbosityLevel};
  }  // end of getMUMPSSolverOptions

  /*!
   * \return the MUMPS solver, or a null pointer on error. Its options are:
   * - `Symmetric` and `PositiveDefinite`: type of the matrix;
   * - `ReuseAnalysis`: if true, the analysis is reused for the matrices of
   *   the same pattern;
   * - `ReorderingStrategy`: `Automatic` (by default), `AMD`, `AMF`, `PORD`,
   *   `METIS`, `ParMETIS`, `Scotch` or `PTScotch`;
   * - `BLRTolerance`: tolerance of the block low-rank factorization (zero,
   *   an exact factorization, by default; an approximate factorization when
   *   positive, whose result is not checked);
   * - `VerbosityLevel`: print level of MUMPS (`ICNTL(4)`, one, errors only,
   *   by default).
   * \param[in, out] ctx: execution context
   * \param[in] fespace: finite element space
   * \param[in] params: options
   */
  [[nodiscard]] static std::unique_ptr<mfem::MUMPSSolver> makeMUMPSSolver(
      Context& ctx,
      FiniteElementSpace<true>& fespace,
      const Parameters& params) {
    using Problem = AbstractNonLinearEvolutionProblem;
    if (!checkParameters(ctx, params, getMUMPSSolverOptions())) {
      return {};
    }
    const auto oreuse_analysis =
        get_if<bool>(ctx, params, "ReuseAnalysis", false);
    if (isInvalid(oreuse_analysis)) {
      return {};
    }
    auto s = std::unique_ptr<mfem::MUMPSSolver>{};
    if (*oreuse_analysis) {
      s = std::make_unique<internals::MUMPSSolverReusingAnalysis>(
          fespace.GetComm());
    } else {
      s = std::make_unique<mfem::MUMPSSolver>(fespace.GetComm());
    }
    const auto osymmetric = get_if<bool>(ctx, params, "Symmetric", false);
    if (isInvalid(osymmetric)) {
      return {};
    }
    const auto opositive_definite =
        get_if<bool>(ctx, params, "PositiveDefinite", false);
    if (isInvalid(opositive_definite)) {
      return {};
    }
    warnAboutMUMPSOversubscription(ctx, fespace.GetComm());
    // errors only, by default
    const auto olvl =
        get_if<int>(ctx, params, Problem::SolverVerbosityLevel, 1);
    if (isInvalid(olvl)) {
      return {};
    }
    s->SetPrintLevel(*olvl);
    if (contains(params, "ReorderingStrategy")) {
      using MUMPSSolver = mfem::MUMPSSolver;
      const auto strategies =
          std::array<std::pair<const char*, MUMPSSolver::ReorderingStrategy>,
                     8>{{{"Automatic", MUMPSSolver::AUTOMATIC},
                         {"AMD", MUMPSSolver::AMD},
                         {"AMF", MUMPSSolver::AMF},
                         {"PORD", MUMPSSolver::PORD},
                         {"METIS", MUMPSSolver::METIS},
                         {"ParMETIS", MUMPSSolver::PARMETIS},
                         {"Scotch", MUMPSSolver::SCOTCH},
                         {"PTScotch", MUMPSSolver::PTSCOTCH}}};
      const auto ostrategy =
          get<std::string>(ctx, params, "ReorderingStrategy");
      if (isInvalid(ostrategy)) {
        return {};
      }
      const auto p = std::find_if(
          strategies.begin(), strategies.end(),
          [&ostrategy](const auto& v) { return *ostrategy == v.first; });
      if (p == strategies.end()) {
        return ctx.registerErrorMessage("invalid reordering strategy '" +
                                        *ostrategy + "' of MUMPS");
      }
      s->SetReorderingStrategy(p->second);
    }
    if (contains(params, "BLRTolerance")) {
#if MFEM_MUMPS_VERSION >= 510
      const auto otol = get<double>(ctx, params, "BLRTolerance");
      if (isInvalid(otol)) {
        return {};
      }
      if (*otol < 0) {
        return ctx.registerErrorMessage(
            "invalid tolerance of the block low-rank factorization of "
            "MUMPS");
      }
      s->SetBLRTol(*otol);
#else  /* MFEM_MUMPS_VERSION >= 510 */
      return ctx.registerErrorMessage(
          "the block low-rank factorization of MUMPS requires MUMPS 5.1");
#endif /* MFEM_MUMPS_VERSION >= 510 */
    }
    if (*osymmetric) {
      if (*opositive_definite) {
        s->SetMatrixSymType(
            mfem::MUMPSSolver::MatType::SYMMETRIC_POSITIVE_DEFINITE);
      } else {
        s->SetMatrixSymType(mfem::MUMPSSolver::MatType::SYMMETRIC_INDEFINITE);
      }
    } else {
      s->SetMatrixSymType(mfem::MUMPSSolver::MatType::UNSYMMETRIC);
    }
    return s;
  }  // end of makeMUMPSSolver

  void declareMUMPSLinearSolvers(LinearSolverFactory<true>& f) {
    declare(f, "MUMPSSolver",
            LinearSolverDescription{
                .library = "MUMPS",
                .kind = LinearSolverKind::DIRECT,
                .placement = LinearSolverPlacement::HOST,
                .preconditioners = AcceptedPreconditioners::NONE,
                .options = getMUMPSSolverOptions(),
                .description = "MUMPS parallel direct solver"},
            [](Context& ctx, FiniteElementSpace<true>& fespace,
               const Parameters& params) -> LinearSolverHandler {
              auto s = makeMUMPSSolver(ctx, fespace, params);
              if (s == nullptr) {
                return {};
              }
              return LinearSolverHandler{
                  std::move(s), std::unique_ptr<LinearSolverPreconditioner>{}};
            });
  }  // end of declareMUMPSLinearSolvers

  void declareMUMPSPreconditioners(PreconditionerFactory<true>& f) {
    declare(f, "MUMPSPreconditioner",
            LinearSolverDescription{
                .library = "MUMPS",
                .kind = LinearSolverKind::PRECONDITIONER,
                .placement = LinearSolverPlacement::HOST,
                .preconditioners = AcceptedPreconditioners::NONE,
                .options = getMUMPSSolverOptions(),
                .description =
                    "factorization of MUMPS applied once, approximate with "
                    "the block low-rank compression (BLRTolerance)"},
            [](Context& ctx, FiniteElementSpace<true>& fespace,
               const Parameters& opts)
                -> std::unique_ptr<LinearSolverPreconditioner> {
              return makeMUMPSSolver(ctx, fespace, opts);
            });
  }  // end of declareMUMPSPreconditioners

}  // end of namespace mfem_mgis::internals

#endif /* defined(MFEM_USE_MPI) && defined(MFEM_MGIS_HAVE_MUMPS) */
