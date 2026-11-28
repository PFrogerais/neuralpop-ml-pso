#include "likelihood.h"

Likelihood::Likelihood(void){
      F=NULL;
      Y=NULL;
}


Likelihood::Likelihood(vector<vector<double> > *y, Filter<double> *f)
{
      Y=y;
      F=f;
}

Likelihood::Likelihood(vector<vector<double> > *y, Filter<double> *f, double   *_first)
{
      Y=y;
      F=f;
      _theta_first=_first;
}
double Likelihood::evaluate(const vector<double> & T)
{
      int k,N;
      if (Y != NULL && F != NULL)
	    {
		  N=(*Y).size();
		  SetTheta(T);
                  F->model->SetSeed(0);
                  F->Init();
		  for(k=0; k<N; k++)
			{
			      
			      if(F->FilterUpdate((*Y)[k]) )
				    {
					  return log(0.0);
				    }
			}
	    }
      else return 0.0;

      return F->LikelihoodGet();
}

int Likelihood::Save(ofstream & file)
{
      F->Save(file);
      return 0;
}

int Likelihood::Load(ifstream & file)
{
      F->Load(file);
      return 0;
}

void Likelihood::SetTheta(const vector<double> & T)
{
      int i, N=Theta.size();

      if (T.size()==N)
	    {
		  for(i=0; i<N; i++)
			*(Theta[i])=T[i];
	    }
      
      else
	    {
		  cout<<"pb : size(T) ="<<T.size()<<" size (Theta) = "<<N<<endl;
	    }
}


void Likelihood::UParamAdd(double *p)
{
      bool flag=true;
      int i, N=Theta.size();

      for (i=0; i<N; i++)
	    if(Theta[i]==p) flag=false;

      if(flag)
	    Theta.push_back(p);
}



void Likelihood::UParamDel(double *p)
{
      int i, N=Theta.size();

      for (i=0; i<N; i++)
	    if(Theta[i]==p)
		  Theta.erase(Theta.begin()+i);
}



void Likelihood::UParamClear(void)
{
      Theta.clear();
}
#ifdef __MPI_USED
void   Likelihood::mpi_write_msg(MPI_MESSAGE & msg)
{
      int i, N= Theta.size();

      msg <<N;
	    
      for(i=0; i<N; i++)
	    {
		  msg<<(Theta[i]-_theta_first);
	    }

      msg<<(*Y);
      F->mpi_write_msg(msg);
}

void   Likelihood::mpi_read_msg(MPI_MESSAGE & msg)
{
      int i, N, D;

      msg >> N;

      UParamClear();
      for(i=0; i<N; i++)
	    {
		  msg >>D;
		  UParamAdd((double*)(_theta_first+D));
	    }

      msg>>(*Y);
      F->mpi_read_msg(msg);
}
#endif
