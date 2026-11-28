#include <FL/Fl.H>
#ifdef __MPI_USED
#include "mpi_communicator.h"
#endif
#include "EKF_ML_SW.h"

int main(int argc, char **argv) {
#ifdef __MPI_USED
  MPI_Init(&argc,&argv);
#endif

  EKF_ML_SW_UI *ui=new EKF_ML_SW_UI;

  Fl::scheme("plastic");

  ui->show(argc,argv);

  while (Fl::wait());

  return 0;
}
