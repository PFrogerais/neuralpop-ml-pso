#ifdef __MPI_USED
#include "mpi_communicator.h"
#endif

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
      vector<vector<double> >  Y      ;

      Hippocamp                      *hippo  = new Hippocamp;
      m_function                     *m      = new m_function(Y,hippo,&(hippo->P.A));


      if (argc==2)
            {
                  infile.open(argv[1]);
            }
      else
            {  
                  cerr<<"usage: "<<argv[0]<<" PROJECT_FILE "<<"mode "<<endl;
                  return 1;
            }
  

      getline(infile,labels);

      m->Load(infile);

      load_unknown_parameters(m,&(hippo->P.A),infile);

      load_signals_name(signals,infile);
      
      load_swarm_parameters(P,infile);
  
      N=signals.size();

      for(i=0; i<N; i++)
            {
                  load_signal(Y,signals[i].c_str());
                  
                  m->SetObservation(Y);
                  
                  swarm_loop(P,signals[i], m, labels);
            }
      
#ifdef __MPI_USED

      mpi_kill_slaves();

#endif



      delete hippo;
      delete m;
      return 0;
}
