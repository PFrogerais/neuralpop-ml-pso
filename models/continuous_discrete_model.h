#ifndef CONT__DIS__MODEL
#define CONT__DIS__MODEL
#include "markovian_model.h"
#include "filter_tools.h"
#include "gaussian_nonlinear_model.h"
#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif


/// \brief continuous discret model:
/// The continuous state : dX(t) = F(X)dt + G(X)*dB
/// The discrete Observation Yk = H (X(tk)) + Vk

class Continuous_Discrete_Model 
{
      gsl_rng * r;
public :

      /// \brief The diffusion matrix
      dgematrix G;

      /// \brief The diffusion matrix of B
      dsymatrix Q;

      /// \brief The covariance matrix of V
      dsymatrix Qv;

      /// \brief The sampling periode Ts=tk - tk-1
      double Ts;

      /// \brief Dimension of the state
      int D;

      /// \brief the mean a priori
      dcovector X0;

      /// \brief the covariance a priori
      dsymatrix R0;

      /// The constructor
      ///
      ///
      Continuous_Discrete_Model(void);

      /// The destructor
      ///
      ///
      ~Continuous_Discrete_Model(void);

      /// \brief the drift function of dX(t) = F(X)dt + G(X)*dB
      ///
      /// @param X the state. 
      ///
      /// @return f(X)
      ///
      virtual dcovector Drift_Function(const dcovector & X)=0;
  
      /// \brief the jacobian of the drift function
      /// evaluate at X
      /// @param X 
      ///
      /// @return the jacobian matrix
      ///
      virtual dgematrix J_Drift_Function(const dcovector & X);

      /// \brief the diffusion function
      ///
      /// @param X the state 
      ///
      /// @return G(X). 
      ///      
      virtual dgematrix Diffusion_Function(const dcovector & X)=0;
  
      /// \brief te observation function y=H(X)
      ///
      /// @param X the state
      ///
      /// @return  the observation
      ///
      virtual dcovector Observation_Function(const dcovector& X)=0;

      ///  \brief the jacobian of the observation function
      ///  evaluate at X
      /// @param X the value
      ///
      /// @return The Jacobian matrix
      ///
      virtual dgematrix J_Observation_Function(const dcovector & X);
  
      /// Draw icrements of the browninan Motion
      ///
      /// @param T The duration
      /// @param res The resolution Delta=Ts/res
      /// @param DB The vector of incremental browninan drawn
      ///
      virtual void Draw_Brownian(const double &T, const int &res, vector<dcovector> & DB);

      /// Set the seed for the RNG to draw browninan
      ///
      /// @param s The seed
      ///
      void SetSeed(const int &s);

      /// Initialized CD model
      ///
      ///
      virtual void Init(void)=0;

      /// Save into a ofstream
      ///
      /// @param file the out file
      ///
      /// @return 
      ///
      virtual  int Save(ofstream & file);

      /// Load from a ifstream 
      ///
      /// @param file the in file
      ///
      /// @return 
      ///
      virtual  int Load(ifstream & file);

#ifdef __MPI_USED

      /// \brief write a message for MPI Communication
      ///
      /// @param msg a MPI message
      /// 
      virtual void   mpi_write_msg(MPI_MESSAGE & msg);
      /// \brief read a message 
      ///
      /// @param msg  a MPI message to read
      ///
      virtual void   mpi_read_msg(MPI_MESSAGE & msg);
#endif

};
typedef  dcovector (Continuous_Discrete_Model::*f_cd_m)(const dcovector &  x);



/// \brief the continuous state equation is discretly approximate
/// by X(tk) = f'(X(tk-1),Wk) 
///
///
class Discrete_Approximation_CD_Model: virtual public  Gaussian_Nonlinear_Model
{
protected :

      int _load(ifstream & file);
      int _save(ofstream & file);


      /// \brief the continuous discrete model
      Continuous_Discrete_Model *cd_model;

      /// \brief  the resolution of the discrete step
      /// Td = Ts * a (Ts = sample duration of discrete observation)
      int alpha;
	
public:


      Discrete_Approximation_CD_Model(void);
      Discrete_Approximation_CD_Model(Continuous_Discrete_Model *m);

      ///  \brief the constructor
      ///
      /// @param m the CD model
      /// @param a the resolution of the discrete step Td = Ts * a (Ts = sample duration of discrete observation)
      ///
      ///
      Discrete_Approximation_CD_Model(Continuous_Discrete_Model *m, const int & a);

      void Simulate(const vector<dcovector> & DB, const int &a_b , vector<vector<double> > & X, vector<vector<double> > &Y);
      dcovector State_Function(const dcovector & X,const dcovector&  W);
      dgematrix Jx_State_Function(const dcovector & X,const dcovector&  W);

      void Get_Linear_Parameters(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &G, dcovector &Xp);

      /// \brief Get the Linearized parameters Scheme in X,W
      ///
      /// @param X The state value
      /// @param W The noise value
      /// @param F The jacobian of f(X,W) in X
      /// @param G The jacobian in f(X,W) in W
      /// @param Xp The prediction Xp = f(X,W)
      ///
      virtual  void Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp)=0;

      dgematrix Jw_State_Function(const dcovector & X,const dcovector&  W);

      dcovector Observation_Function(const dcovector& X);
      virtual dgematrix J_Observation_Function(const dcovector& X);

      virtual  dcovector Scheme(const dcovector &X, const dcovector &W)=0; 

      virtual  dgematrix Jx_Scheme(const dcovector &X, const dcovector &W)=0; 
      virtual  dgematrix Jw_Scheme(const dcovector &X, const dcovector &W)=0; 

      virtual void Init(void);
      virtual int Save(ofstream & file);
      virtual int Load(ifstream & file);

      void Set_Alpha(const int & a);
      int Get_Alpha(void);

#ifdef __MPI_USED

      /// \brief write a message for MPI Communication
      ///
      /// @param msg a MPI message
      ///
      virtual void   mpi_write_msg(MPI_MESSAGE & msg);

      /// \brief read a message for MPI Communication
      ///
      /// @param msg a MPI message
      ///
      virtual void   mpi_read_msg(MPI_MESSAGE & msg);
#endif
};


/// \brief continuous discret model: 
/// the state SDE is discretly approximate by an Euler method 
///
class Euler_CD_Model :virtual public Discrete_Approximation_CD_Model
{

public :
      Euler_CD_Model(void);

      Euler_CD_Model(Continuous_Discrete_Model *m, const int & a);

      dcovector Scheme(const dcovector & X,const dcovector & W);

      void Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp);

      dgematrix Jx_Scheme(const dcovector &X, const dcovector &W);

      dgematrix Jw_Scheme(const dcovector &X, const dcovector &W);
};




/// \brief continuous discret model: 
/// the state SDE is discretly approximate by an Sstochastic runge kutta  method 
///

class SRK4_CD_Model : virtual public Discrete_Approximation_CD_Model
{

public :
      SRK4_CD_Model(void);

      SRK4_CD_Model(Continuous_Discrete_Model *m,const int & a);

      dcovector Scheme(const dcovector & X,const dcovector & W);

      void Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp);

      dgematrix Jx_Scheme(const dcovector &X, const dcovector &W);

      dgematrix Jw_Scheme(const dcovector &X, const dcovector &W);
};

/// \brief continuous discret model: 
/// the state SDE is discretly approximate by an Sstochastic Heun  method 
///
class Heun_CD_Model : virtual public Discrete_Approximation_CD_Model
{

public :
      Heun_CD_Model(void);

      Heun_CD_Model(Continuous_Discrete_Model *m,const int & a);

      dcovector Scheme(const dcovector & X,const dcovector & W);

      dgematrix Jx_Scheme(const dcovector &X, const dcovector &W);

      dgematrix Jw_Scheme(const dcovector &X, const dcovector &W);

      void Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp);
};

/// \brief continuous discret model: 
/// the state SDE is discretly approximate by Ozaki  method 
///
class Ozaki_CD_Model : virtual public Discrete_Approximation_CD_Model
{

public :
      Ozaki_CD_Model(void);

      Ozaki_CD_Model(Continuous_Discrete_Model *m,const int & a);

      dcovector Scheme(const dcovector & X,const dcovector & W);

      dgematrix Jx_Scheme(const dcovector &X, const dcovector &W);

      dgematrix Jw_Scheme(const dcovector &X, const dcovector &W);

      void Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp);
};





//       ----     useful functions :

dcovector paste(const vector<dcovector> & U);

int cut(vector<dcovector> & U,const dcovector & X, const int & n);

dsymatrix copy(const dsymatrix & X, const int & a);

dcovector copy(const dcovector & X, const int & n);

dgematrix copy(const dgematrix & X, const int & a);

dgematrix paste(const vector<dgematrix> & G);


dgematrix cat(const vector<dgematrix> &V);
#endif
