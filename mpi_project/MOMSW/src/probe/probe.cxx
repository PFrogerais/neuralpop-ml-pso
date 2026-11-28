#include <FL/Fl.H>
#ifdef __MPI_USED
#include "mpi_communicator.h"
#endif
#include "MOM_SW.h"

int main(int argc, char **argv) {
#ifdef __MPI_USED
  MPI_Init(&argc,&argv);
#endif

  MOM_SW_UI *ui=new MOM_SW_UI;

  Fl::scheme("plastic");

  ui->show(argc,argv);

  while (Fl::wait());

  return 0;
}
