#ifndef VECTOR_MPI_H
#define VECTOR_MPI_H

#include <vector>
#include "mpi_communicator.h"
#include "cpplapack.h"

template <class T2, template<class T> class vector >
MPI_MESSAGE& operator <<(MPI_MESSAGE &mpi_message, const vector<T2> &object);

template <class T2, template<class T> class vector >
void operator >>(MPI_MESSAGE &mpi_message, vector<T2> &object);



#include "vector_mpi.tpp"
#endif
