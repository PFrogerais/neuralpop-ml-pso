#ifndef __MARKOV_MODEL_H
#define __MARKOV_MODEL_H
#include <iostream>
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include <vector>
#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif



using namespace std;

struct Tracked_Parameter{
      /** \brief parameter to track
       */
      double *param;
      /** \brief diffusion parameter
       */
      double sig;
      /** \brief Mean of the initial position
       */
      double p0;
      /** \brief Deviation of the initial position
       */
      double sig0;
};
/** \brief A Markovian model which p(Xk|Xk-1) is simulable and p(Yk|Xk) evaluable
 */
template<typename V, typename W>
class Markovian_Model{
public:
      gsl_rng * r;
  
      /** \brief Parameter to track
       */
      vector<Tracked_Parameter> Alpha;
      /** \brief The constructor
       */
      Markovian_Model(void);
      /** \brief The destructor
       */
      virtual ~Markovian_Model(void);

      virtual void  Init(void)=0; 
      /** \brief Draw a sample from p(X0)
       */
      virtual  vector<V> DrawInit(void) =0;
      /** \brief Draw a sample from the transition densisty p(Xk|Xk-1)
       *\param Xkm1 X(k-1) the preceding state
       */
      virtual  vector<V> DrawTransition(const vector<V> & Xkm1) =0;
      /** \brief calculate the value of the density of probability of Y given X : p(Y|X)
       *\param Xk the state at k
       *\return the simulated observation
       */
      virtual  vector<V> DrawObservation(const vector<V> & Xk) =0;
      /** \brief calculate the value of the density of probability of Y given X : p(Y|X)
       *\param Y the osbervation
       *\param X the state
       *\return the value of the density
       */
      virtual  W ObservationDensity(const vector<V> & Y, 
				    const vector<V> & X) =0;
  
      /** \brief simulate the markovian system
       *\param N the duration
       *\param X the state trajectory
       *\param Y the output
       */
      void  Simulate(const int & N, vector<vector<V> > & X , vector<vector<V> >& Y);


      /** \brief set a value to the tracked parameters
       *\param T the value of the parameter
       */
      virtual void SetAlpha(const vector<double> & A);

      virtual  int Save(ofstream & file)=0;

      virtual  int Load(ifstream & file)=0;


      vector<V>  DrawTrackedParameters(const vector<V> Akm1);
      vector<V>  InitDrawTrackedParameters();

      void TParamAdd(double *p, double sig, double sig0);
      /** \brief add a unknown parameter to track
       *\param p the adress of the tracked parameter to delete
       */
      void TParamDel(double *p);
      /** \brief clear the vector of tracked parameters
       */
      void TParamClear(void);

      /** \brief set a seed of the different random number generators
       */
      void SetSeed(const int &s);
  
#ifdef __MPI_USED
      /** \brief write a message for MPI Communication
       *\param msg a MPI message
       */
      virtual   void   mpi_write_msg(MPI_MESSAGE & msg)=0;
  
      /** \brief read a message for MPI Communication
       *\param msg a MPI message
       */
      virtual  void  mpi_read_msg(MPI_MESSAGE & msg)=0;
#endif
};


/** \brief a Markovian model which p(Xk|Yk,Xk-1) is simulable and p(Yk|Xk-1) calculable
 */
template<typename V, typename W>
class Markovian_Opt_Model:virtual public Markovian_Model<V,W>
{
public:
      /** \brief The constructor
       */
      Markovian_Opt_Model(void):Markovian_Model<V,W>::Markovian_Model(){};

      /** \brief Draw a sample from the optimal densisty p(Xk|Yk,Xk-1)
       *\param Yk the obseration at k
       *\param Xkm1 X(k-1) the  state value at k-1
       */
      virtual  vector<V> DrawOptimal(const vector<V> & Yk,
				     const vector<V> & Xkm1) =0;
      /** \brief calculate the value of the density of probability of Yk given Xk-1 : p(Yk|Xk-1)
       *\param Yk the osbervation at k
       *\param Xkm1 the state at k-1
       *\return the value of the density
       */

      virtual  W ObsOptimalDensity(const vector<V> & Yk,
				   const vector<V> &Xkm1) =0;
};


template< typename V, typename W>
Markovian_Model<V,W>::Markovian_Model(void)
{
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);
      gsl_rng_set(r,time(0)); 
}


template< typename V, typename W>
Markovian_Model<V,W>::~Markovian_Model(void)
{
      gsl_rng_free(r); 
}


template< typename V, typename W>
void Markovian_Model<V,W>::Simulate(const int & N, vector<vector<V> > & X , vector<vector<V> > & Y){

      X.clear();
      Y.clear();
      X.push_back(DrawInit());
      Y.push_back(DrawObservation(X[0]));
  
      for (int i=1;i<N;i++){
	    X.push_back(DrawTransition(X[i-1]));
	    Y.push_back(DrawObservation(X[i]));
      }
}


template< typename V, typename W>
void Markovian_Model<V,W>::SetSeed(const int & s)
{
      gsl_rng_set(r,s); 
}





template< typename V, typename W>
void Markovian_Model<V,W>::SetAlpha(const vector<double> & A)
{
      if (A.size()==Alpha.size())
	    for(int i=0;i<Alpha.size();i++)
		  *(Alpha[i].param)=A[i];
      else cout<<"pb : size(A) ="<<A.size()<<" size (Alpha) = "<<Alpha.size()<<endl;
}



template< typename V, typename W>
void Markovian_Model<V,W>::TParamAdd(double *p,double sig, double sig0)
{

      bool flag=true;
      Tracked_Parameter P;
      int i;

      for (i=0;i<Alpha.size();i++)
	    if(Alpha[i].param==p) flag=false;

      if(flag){
	    P.sig=sig;
	    P.sig0=sig0;
	    P.p0=*p;
	    P.param=p;
	    Alpha.push_back(P);
      }
}


template< typename V, typename W>
void Markovian_Model<V,W>::TParamDel(double *p)
{
      int i;

      for (i=0;i<Alpha.size();i++)
	    if(Alpha[i].param==p)
		  Alpha.erase(Alpha.begin()+i);
}

template< typename V, typename W>
void Markovian_Model<V,W>::TParamClear(void)
{
      Alpha.clear();
}

template< typename V, typename W>
vector<V>  Markovian_Model<V,W>::DrawTrackedParameters(const vector<V> Akm1)
{
      int Na=Alpha.size();
      vector<V> Ak(Na);
      double w;
      int i;

      for(i=0;i<Na;i++){
	    w=(V)gsl_ran_gaussian(r,Alpha[i].sig);
	    Ak[i]=Akm1[i]+w;
      }
      return Ak;
}


template< typename V, typename W>
vector<V>  Markovian_Model<V,W>::InitDrawTrackedParameters(void)
{
      int Na=Alpha.size();
      vector<V> A0(Na);
      double w;
      int i;

      for(i=0;i<Na;i++){
	    w=(V)gsl_ran_gaussian(r,Alpha[i].sig0);
	    A0[i]=Alpha[i].p0 + w;
	    cout<<*(Alpha[i].param)<<'\t'<<A0[i]<<'\t'<<w<<endl;
      }
      return A0;
}

#endif
