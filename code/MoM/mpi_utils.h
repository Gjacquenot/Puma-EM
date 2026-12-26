/* Helpers on top of the MPI C API. The MPI C++ bindings (MPI::) were removed in
   MPI-3 and recent MPI distributions no longer provide them. */
#ifndef MPI_UTILS_H
#define MPI_UTILS_H

#include <mpi.h>

inline int mpiRank() {
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}

inline int mpiSize() {
  int size;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  return size;
}

#endif
