#include "pso_particle.h"
#include "hippocamp_model.h"
#include "moment_function.h"
#include "mpi_tools.h"

int main(int argc, char **argv)
{
      MPI_Init(&argc,&argv);
      vector<vector<double> >        Y;
      Hippocamp                      *hippo      = new Hippocamp;
      m_function                     *m       = new m_function(Y,hippo,&(hippo->P.A));
      
      while(mpi_work(m));
      


      delete hippo;
      delete m;

      MPI_Complete();
      
      return 0;
}
