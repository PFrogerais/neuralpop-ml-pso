#ifndef GAUSS__NLIN__MODEL
#define GAUSS__NLIN__MODEL

#define __GAUSSIAN  0
#define __NOISELESS 1
#define __NOISY     2

#include "cpplapack.h"
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include "markovian_model.h"
#include "filter_tools.h"

#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif

using namespace std;
using namespace CPPL;


///
/// \brief Gaussian Nonlinear Model
/// The state : X(k) = F (Xk-1, Wk)
/// The Observation Y(k) = H (X(k)) + V
///

class Gaussian_Nonlinear_Model: virtual public Markovian_Opt_Model<double,long double>

{
public :

      /// \brief The covariance matrix of W 
      dsymatrix Qw;

      /// \brief The covariance matrix of V
      dsymatrix Qv;
      
      /// \brief The mode to generate a sample from p(X0)
      int Init_Draw_Mode;

      /// \brief The cloud of the init density p(X0)
      vector<vector<double> > Init_Cloud;

      /// \brief to count
      int cmpt;

      /// \brief The covariance matrix of p(X0)
      dsymatrix R0;

      ///\brief The mean of p(X0)
      dcovector X0;

      Gaussian_Nonlinear_Model(void);

      /// \brief Init The model if needed
      ///
      /// 
      virtual void  Init(void); 

      /// \brief Get Init Cloud from a simulation
      ///
      ///
      virtual void Get_From_Simulation(void);
      /// \brief The state Xk=F(Xk-1,Wk)
      ///
      /// @param X The state at k-1
      /// @param W The Noise 
      ///
      /// @return The state at k
      ///
      virtual dcovector State_Function(const dcovector & X,const dcovector&  W)=0;

      /// \brief The observation Yk=H(Xk) + Vk
      ///
      /// @param X The state at k
      ///
      /// @return The observation at k
      ///
      virtual dcovector Observation_Function(const dcovector& X)=0;

      /// \brief the jacobian of the observation function
      /// evaluate at X
      /// @param X 
      ///
      /// @return The jacobian matrix
      ///
      virtual dgematrix J_Observation_Function(const dcovector & X);

      /// \brief the X jacobian of the State function
      /// evaluate at X,W
      /// @param X evaluate at X
      /// @param W evalate at W
      ///
      /// @return The jacobian matrix
      ///
      virtual dgematrix Jx_State_Function(const dcovector & X,const dcovector&  W);

      /// \brief the W jacobian of the State function
      /// evaluate at X,W
      /// @param X evaluate at X
      /// @param W evalate at W
      ///
      /// @return The jacobian matrix
      ///
      virtual dgematrix Jw_State_Function(const dcovector & X,const dcovector&  W);

      /// \brief computed linearized parameter for EKF in X,W
      ///
      /// @param X The state value
      /// @param W The noise value
      /// @param F The jacobian of f(X,W) in X
      /// @param G The jacobian in f(X,W) in W
      /// @param Xp The prediction Xp = f(X,W)
      ///
      virtual void Get_Linear_Parameters(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &G, dcovector &Xp);

      vector<double> DrawInit(void);

      vector<double> DrawTransition(const vector<double> & Xkm1);

      vector<double> DrawObservation(const vector<double> & X);

      vector<double> DrawOptimal(const vector<double> & ,const vector<double> & Xkm1);

      long double ObsOptimalDensity(const vector<double> & Yk, const vector<double> &Xkm1);

      long double ObservationDensity(const vector<double> & Y,const vector<double> & X);

      virtual  int Save(ofstream & file);

      virtual  int Load(ifstream & file);

#ifdef __MPI_USED
      /// \brief write a message for MPI Communication
      ///
      /// @param msg  a MPI messag
      ///
      virtual void   mpi_write_msg(MPI_MESSAGE & msg);

      /// \brief read a message 
      ///
      /// @param msg a MPI message to read
      ///
      virtual void   mpi_read_msg(MPI_MESSAGE & msg);
#endif


};


typedef  dcovector (Gaussian_Nonlinear_Model::*GNM_METHOD)(const dcovector &  x);
typedef  dcovector (Gaussian_Nonlinear_Model::*GNM_METHOD_2P)(const dcovector &  x,const dcovector &  w);

template<class T,typename F>
dgematrix numerical_jacobian(T * m, F function, const dcovector & X){
      int i,j,N=X.l;
      dcovector Ji,dx(N);
      dgematrix J;
      double eps=1e-10,x;
      dx.zero();
  
      dx(0)=eps;	
      Ji=((m->*function)(X+dx)-(m->*function)(X))/eps;
      J.resize(Ji.l,N);
      for(j=0;j<Ji.l;j++)
	    J(j,0)=Ji(j);
      dx.zero();
      for(i=1;i<N;i++){
	    dx(i)=eps;	
	    Ji=((m->*function)(X+dx)-(m->*function)(X))/eps;
    
	    for(j=0;j<Ji.l;j++)
		  J(j,i)=Ji(j);
    
	    dx.zero();
      }
      return J;	
}


template<class T,typename F>
dgematrix numerical_jacobian_p1(T * m, F function, const dcovector & X,const dcovector &W){
      int i,j,N=X.l;
      dcovector Ji,dx(N);
      dgematrix J;
      double eps=1e-10,x;
      dx.zero();
  
      dx(0)=eps;	
      Ji=((m->*function)(X+dx,W)-(m->*function)(X,W))/eps;
      J.resize(Ji.l,N);
      for(j=0;j<Ji.l;j++)
	    J(j,0)=Ji(j);
      dx.zero();
      for(i=1;i<N;i++){
	    dx(i)=eps;	
	    Ji=((m->*function)(X+dx,W)-(m->*function)(X,W))/eps;
    
	    for(j=0;j<Ji.l;j++)
		  J(j,i)=Ji(j);
    
	    dx.zero();
      }
      return J;	
}


template<class T,typename F>
dgematrix numerical_jacobian_p2(T * m, F function, const dcovector & X,const dcovector &W){
      int i,j,N=W.l;
      dcovector Ji,dw(N);
      dgematrix J;
      double eps=1e-10,w;
      dw.zero();
  
      dw(0)=eps;	
      Ji=((m->*function)(X,W+dw)-(m->*function)(X,W))/eps;
      J.resize(Ji.l,N);
      for(j=0;j<Ji.l;j++)
	    J(j,0)=Ji(j);
      dw.zero();
      for(i=1;i<N;i++){
	    dw(i)=eps;	
	    Ji=((m->*function)(X,W + dw)-(m->*function)(X,W))/eps;
    
	    for(j=0;j<Ji.l;j++)
		  J(j,i)=Ji(j);
    
	    dw.zero();
      }
      return J;	
}



#endif

