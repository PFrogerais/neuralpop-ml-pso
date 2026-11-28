#include "mpi_tools.h"

void mpi_kill_slaves(void){
  MPI_SENDER sender;
  MPI_MESSAGE msg;
  sender.Send(DIE_TAG,msg,POINT_TO_POINT);
  MPI_Complete();
}
