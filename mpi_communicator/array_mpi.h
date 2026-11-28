#ifndef ARRAY_MPI_H__INCLUDED
#define ARRAY_MPI_H__INCLUDED

#include "mpi_communicator.h"

template <class T2, template<class T> class ARRAY > MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const ARRAY<T2>& object);
template <class T2, template<class T> class ARRAY > void operator >>(MPI_MESSAGE& mpi_message, ARRAY<T2>& object);

// IMPLEMENTATION
#include "array_mpi.tpp"

#endif
