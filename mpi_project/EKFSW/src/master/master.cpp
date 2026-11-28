#ifdef __MPI_USED
#include "mpi_communicator.h"
#endif

#include "hippocamp_model.h"
#include "extended_kalman_filter.h"
#include "tools.h"

#define  __NORMAL   0
#define  __CONTINUE 1

int main(int argc, char **argv) 
{
#ifdef __MPI_USED
  MPI_Init(&argc,&argv);
#endif

  Swarm_Parameters         P      ;
  vector<string>           signals;
  ifstream                 infile ;
  ofstream                 outfile;
  int                      i      ;
  int                      N      ;  
  string                   labels ;

  vector<vector<double> >        *Y           = new vector<vector<double> > ;
  Hippocamp                      *hippo       = new Hippocamp;
  SRK4_CD_Model                  *srk4_hippo  = new SRK4_CD_Model(hippo,1);
  Extended_Kalman_Filter<double> *filter      = new Extended_Kalman_Filter<double>(srk4_hippo);
  Likelihood                     *lkld        = new Likelihood(Y,filter,&(hippo->P.A));

  
  if (argc==2)
	{
	      infile.open(argv[1]);
	}
  else
	{  
	      cerr<<"usage: "<<argv[0]<<" PROJECT_FILE"<<"mode "<<endl;
	      return 1;
	}
  

  getline(infile,labels);

  lkld->Load(infile);

  load_unknown_parameters(lkld,&(hippo->P.A),infile);
  load_signals_name(signals,infile);
  load_swarm_parameters(P,infile);
  
  N=signals.size();
  for(i=0; i<N; i++)
	{
	      load_signal((*Y),signals[i].c_str());
	      swarm_loop(P,signals[i], lkld, labels);
	}
  
#ifdef __MPI_USED
   mpi_kill_slaves();
#endif


  delete Y;
  delete srk4_hippo;
  delete filter;
  delete hippo;
  delete lkld;
  return 0;
}



