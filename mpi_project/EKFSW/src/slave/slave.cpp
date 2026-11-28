#include "pso_particle.h"
#include "hippocamp_model.h"
#include "extended_kalman_filter.h"
#include "likelihood.h"
#include "mpi_tools.h"

int main(int argc, char **argv)
{
      MPI_Init(&argc,&argv);
      vector<vector<double> >        *Y          = new vector<vector<double> >;
      Hippocamp                      *hippo      = new Hippocamp;
      SRK4_CD_Model                  *srk4_hippo = new SRK4_CD_Model(hippo,1);
      Extended_Kalman_Filter<double> *filter     = new Extended_Kalman_Filter<double>(srk4_hippo);
      Likelihood                     *lkld       = new Likelihood (Y,filter,&(hippo->P.A));

      while(mpi_work(lkld));
      

      delete Y;
      delete hippo;
      delete srk4_hippo;
      delete filter;
      delete lkld;

      MPI_Complete();
      
      return 0;
}
