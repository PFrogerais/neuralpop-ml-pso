#ifndef __MPI_TOOLS__H
#define __MPI_TOOLS__H

#define PARAM_TAG 1001
#define WORK_TAG 1002
#define INIT_TAG 1003
#include "particle.h"
#include "mpi_communicator.h"
template<typename THETA,typename F> 
  //bool mpi_work(Particle<THETA,F> *particle);
bool mpi_work(ps_function<THETA,F> *f);

void mpi_kill_slaves(void);

#include "mpi_tools.tpp"
#endif
