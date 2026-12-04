/*!
 * \file   memory-report.hxx
 * \brief  Memory of the processes at a point of a computation (option
 * --memory-report of the beam): the resident set (`VmRSS` of
 * /proc/self/status), its high-water mark since the start of the process
 * (`VmHWM`) and the bytes in use in the heap of the C library (`mallinfo2`:
 * small blocks and blocks allocated by mmap), each as its mean and its
 * maximum over the processes, printed by the first process:
 *
 *   memory <label>: rss <mean> <max> | hwm <mean> <max> | heap <mean> <max>
 *   GB (mean, max over <n> processes)
 *
 * Collective: called by all the processes of the communicator.
 */

#ifndef PROTO_CASES_BEAM_MEMORY_REPORT_HXX
#define PROTO_CASES_BEAM_MEMORY_REPORT_HXX

#include <malloc.h>
#include <array>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <string>
#include <mpi.h>

namespace proto {

  //! \brief print the memory of the processes (see the file)
  inline void reportMemory(const std::string& label,
                           MPI_Comm comm = MPI_COMM_WORLD) {
    // resident set, its high-water mark, heap in use (GB)
    auto values = std::array<double, 3>{};
    if (auto* const f = std::fopen("/proc/self/status", "r"); f != nullptr) {
      char line[256];
      while (std::fgets(line, sizeof(line), f) != nullptr) {
        long kb = 0;
        if (std::sscanf(line, "VmRSS: %ld kB", &kb) == 1) {
          values[0] = static_cast<double>(kb) * 1024 / 1e9;
        } else if (std::sscanf(line, "VmHWM: %ld kB", &kb) == 1) {
          values[1] = static_cast<double>(kb) * 1024 / 1e9;
        }
      }
      std::fclose(f);
    }
    const auto heap = mallinfo2();
    values[2] = static_cast<double>(heap.uordblks + heap.hblkhd) / 1e9;
    auto sums = std::array<double, 3>{};
    auto maxima = std::array<double, 3>{};
    MPI_Reduce(values.data(), sums.data(), 3, MPI_DOUBLE, MPI_SUM, 0, comm);
    MPI_Reduce(values.data(), maxima.data(), 3, MPI_DOUBLE, MPI_MAX, 0, comm);
    auto rank = 0;
    auto size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    if (rank == 0) {
      const auto flags = std::cout.flags();
      std::cout << std::fixed << std::setprecision(3) << "memory " << label
                << ": rss " << sums[0] / size << ' ' << maxima[0] << " | hwm "
                << sums[1] / size << ' ' << maxima[1] << " | heap "
                << sums[2] / size << ' ' << maxima[2]
                << " GB (mean, max over " << size << " processes)"
                << std::endl;
      std::cout.flags(flags);
    }
  }  // end of reportMemory

}  // end of namespace proto

#endif /* PROTO_CASES_BEAM_MEMORY_REPORT_HXX */
