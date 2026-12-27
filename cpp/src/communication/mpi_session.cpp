#ifdef WASL_ENABLE_MPI

#include "communication/mpi_session.hpp"

#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include <mpi.h>

namespace wasl {

void ensure_mpi_initialized() {
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (initialized != 0)
    return;
  MPI_Init(nullptr, nullptr);
  std::atexit([] {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (finalized == 0)
      MPI_Finalize();
  });
}

int world_rank() {
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}

int world_size() {
  int size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  return size;
}

double world_sum(double value) {
  double result = 0.0;
  MPI_Allreduce(&value, &result, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return result;
}

double world_max(double value) {
  double result = 0.0;
  MPI_Allreduce(&value, &result, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return result;
}

bool world_agree(bool ok) {
  const int local = ok ? 1 : 0;
  int result = 0;
  MPI_Allreduce(&local, &result, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return result != 0;
}

void require_two_ranks(const std::string &operation) {
  if (world_size() != 2)
    throw std::runtime_error(operation + ": exactly two ranks are required");
}

std::string broadcast_from_root(std::string value) {
  auto size = static_cast<std::uint64_t>(value.size());
  MPI_Bcast(&size, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);
  if (size > static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
    throw std::runtime_error("MPI broadcast: string is too large");
  if (world_rank() != 0)
    value.resize(size);
  MPI_Bcast(value.data(), static_cast<int>(size), MPI_CHAR, 0, MPI_COMM_WORLD);
  return value;
}

} // namespace wasl

#endif
