#include "tools.h"
void load_swarm_parameters(Swarm_Parameters &P, ifstream &infile)
{
      int i, N;
      infile>>P.Nadv;
      infile>>P.Np;
      infile>>P.itmax;
      infile>>P.dev_min;
      infile>>P.Phi;

      infile>>N;
      P.Xmin.resize(N);
      P.Xmax.resize(N);

      for(i=0; i<N; i++)
	    infile>>P.Xmin[i];
      for(i=0; i<N; i++)
	    infile>>P.Xmax[i];
}

void save_swarm_parameters(const  Swarm_Parameters &P, ofstream &outfile)
{
      int i,N;
      
      outfile<<P.Nadv<<endl;
      outfile<<P.Np<<endl;
      outfile<<P.itmax<<endl;
      outfile<<P.dev_min<<endl;
      outfile<<P.Phi<<endl;

      N=P.Xmin.size();
      outfile<<N<<endl;
      for(i=0; i<N; i++)
	    outfile<<P.Xmin[i]<<endl;
      for(i=0; i<N; i++)
	    outfile<<P.Xmax[i]<<endl;
}

void save_signals_name(const vector<string> &signals, ofstream &outfile)
{
      int i,N=signals.size();
      outfile<< N <<endl;
      for(i=0; i<N; i++)
	    outfile<<signals[i]<<endl;
}

void load_signals_name(vector<string> &signals, ifstream &infile)
{
      int i,N;
      infile>>N;
      signals.resize(N);
      for(i=0; i<N; i++)
	    infile>>signals[i];
}

void save_unknown_parameters(m_function *l,double *_begin,ofstream &outfile)
{
      int i, N=l->Theta.size();
      outfile<<N<<endl;
      for (i=0; i<N; i++)
	    outfile<<(l->Theta[i]-_begin)<<endl;
}

void load_unknown_parameters(m_function *l,double *_begin,ifstream &infile)
{
      int i, N, k;
      infile>>N;
      l->UParamClear();
      for(i=0; i<N; i++)
	    {
		  infile>>k;
		  l->UParamAdd((double*)(_begin + k));
	    }
      
}

void swarm_loop(const Swarm_Parameters &P, const string &name, ps_function<double,double> *f, const string &labels)
{

      double   gamma    ;
      string   s=name   ;
      int      k        ;
      int      p        ;
      //fstream  swa_file ;
      ofstream lst_file ;

      RandomSwarm<double, double>  *swarm       = new RandomSwarm<double, double>;
      PSO_Particle<double, double> *pso         = new PSO_Particle<double, double>[P.Np];
      
      p=s.find(".dat");
      s.replace(p,4,".swa");
      clog<<s<<endl;
      for (k=0; k<P.Np; k++)
            {
                  pso[k].phi=P.Phi;
                  swarm->AddParticle(&(pso[k]));
            }

      ofstream swa_file(s.c_str(),ios_base::trunc);
      if(swa_file)
            {
                  
                  swa_file<<labels<<endl;
                  
                  swarm->Nl=P.Nadv;

                  swarm->Init(P.Xmin, P.Xmax, f);
      
                  for(k=0; k<P.itmax; k++)
                        {
                              swarm->Link();
                              swarm->Update();

                              clog<<"iteration: "<<k<<endl;
                              clog<<"Best Position: "<<(swarm->GetBestParticle())->BestPosition
                                  <<" score = "<<(swarm->GetBestParticle())->BestScore<<endl;
                              

                              swa_file<<*swarm<<endl<<endl;
                              p=swa_file.tellp();
                              swa_file<<"# "<<P.Xmin.size()<<endl;
                              swa_file<<"# "<<k<<endl;
                              swa_file.seekp(p);

                              gamma = swarm->GetDeviation();
                              clog<<"deviation = "<<gamma<<endl;


                              if(gamma<P.dev_min) break;                              
                        }

                  swa_file.close();

                  cout<<(swarm->GetBestParticle())->BestPosition <<(swarm->GetBestParticle())->BestScore<<endl;
            }
      else
            {
                  cerr<<"-- ERROR SWA FILE"<<endl;
            }
      

      delete[] pso;
      delete   swarm;
}  
