#include "map_function.h"

MCMAP_Function::MCMAP_Function(const vector<vector<double> > & Obs,
	       const int & N,
	       SI_Sampler<double,long double> *s): MC_likelihood (Obs,N,s){
  vector<double*> vp=(s->model)->Theta;
  int i,Nt=vp.size();
  double x;
  for(i=0;i<Nt;i++){
    x=*(vp[i]);
    Mean.push_back(x);
    Sigma.push_back(x/3.);
  }
}

MCMAP_Function::MCMAP_Function(SI_Sampler<double,long double> *s): MC_likelihood (s){
  vector<double*> vp=(s->model)->Theta;
  int i,N=vp.size();
  double x;
  for(i=0;i<N;i++){
    x=*(vp[i]);
    Mean.push_back(x);
    Sigma.push_back(x/3.);
  }
}
MCMAP_Function::MCMAP_Function(const vector<double> & Obs, 
	       const int & N, 
	       SI_Sampler<double,long double> *s):MC_likelihood (Obs,N,s){
  vector<double*> vp=(s->model)->Theta;
  int i,Nt=vp.size();
  double x;
  for(i=0;i<Nt;i++){
    x=*(vp[i]);
    Mean.push_back(x);
    Sigma.push_back(x/3.);
  }
}
int  MCMAP_Function::Set_Gaussian(const vector<double> &M, const vector<double> & S){
  int N=M.size();
  if(S.size()!=N) return 1;
  if(Mean.size()!=N) return 1;
  if(Sigma.size()!=N) return 1;
  
  Mean=M;
  Sigma=S;
  return 0;
  
}
int  MCMAP_Function::Get_Gaussian( vector<double> &M,  vector<double> & S){
  M=Mean;
  S=Sigma;

  return 0;
}
double MCMAP_Function::evaluate(const vector<double> & Theta){
  double v =  MC_likelihood::evaluate(Theta);
  int i,N;
  N=Mean.size();

  if (Theta.size()==N){
    for (i=0;i<N;i++){
      v-=(1./(Sigma[i]*Sigma[i]))*(Mean[i]-Theta[i])*(Mean[i]-Theta[i]);
    }
  }else cout<<"Dimension pb : size(Theta)="<<Theta.size()<<" and size(Mean) = "<<Mean.size()<<endl;

  return v;
  
}

int MCMAP_Function::Save(ofstream & file){
  int N=Sigma.size(),i;
  file<<N<<endl;
  for(i=0;i<N;i++)
    file<<Sigma[i]<<endl;
  N=Mean.size();
  file<<N<<endl;
  for(i=0;i<N;i++)
    file<<Mean[i]<<endl;

  MC_likelihood::Save(file);
}

int MCMAP_Function::Load(ifstream & file){
  int N,i;
  file>>N;
  Sigma.resize(N);
  for(i=0;i<N;i++)
    file>>Sigma[i];
  N=Mean.size();
  file>>N;
  Mean.resize(N);
  for(i=0;i<N;i++)
    file>>Mean[i];
  MC_likelihood::Load(file);
}


#ifdef __MPI_USED

void  MCMAP_Function::mpi_write_msg(MPI_MESSAGE & msg){
  msg<<Mean;
  msg<<Sigma;
  
  MC_likelihood::mpi_write_msg(msg);
}

void   MCMAP_Function::mpi_read_msg(MPI_MESSAGE & msg){
  msg>>Mean;
  msg>>Sigma;
    MC_likelihood::mpi_read_msg(msg);
}
#endif
