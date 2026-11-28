#ifndef OPT_HIPP_SYSTEM
#define OPT_HIPP_SYSTEM
#include "cpplapack.h"
#include "markovian_model.h"
#include "gaussian_nonlinear_model.h"
#include "continuous_discrete_model.h"


#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif

#define Netat 11   // Dimension of the state 
#define _1_2pi 0.1591549431

#define __ZERO_INIT 0
#define __MEAN_INIT 1
#define __RAN_INIT 2
using namespace CPPL;


struct H_Param {

      // synaptic constants :
      double A;
      double B;
      double G;

      // cstes de tps synaptiques
      double a ;
      double b ;
      double g ;

      //  System noise
      double MOY ;
      double SIG ;

      // output Gain
      double GPH ;

      // Connectivity constants
      double C1 ;
      double C2 ;
      double C3 ;
      double C4 ;
      double C5 ;
      double C6 ;
      double C7 ;


      // param. sigmoide
      double v0 ;
      double e0 ;
      double r  ;

      // param of the high pass filter
      double To  ;

      // smpling frequency
      double  Fech ;

      // discretization frequency
      double Fsim;
};


void operator >>(istream& s, H_Param & P );
ostream& operator <<(ostream &s, const H_Param &P);


#ifdef __MPI_USED

MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const H_Param & P);

void operator >>(MPI_MESSAGE& mpi_message, H_Param & P);

#endif

class Hippocamp : public Continuous_Discrete_Model
{
public :
      int Permanent_Init;
      H_Param P;
      Hippocamp(void);
      double sigm(const double & u);
      double dsigm_du(const double & u);
      dcovector Drift_Function(const dcovector & X);
      dgematrix J_Drift_Function(const dcovector & X);
      dcovector Observation_Function(const dcovector& X);
      dgematrix Diffusion_Function(const dcovector & X);
      void Init(void);
      int Save(ofstream & file);
      int Load(ifstream & file);

#ifdef __MPI_USED
      /**\brief write a message for MPI Communication
       *\param msg a MPI message
       */
      virtual void   mpi_write_msg(MPI_MESSAGE & msg);
      /**\brief read a message 
       *\param msg a MPI message to read
       */
      virtual void   mpi_read_msg(MPI_MESSAGE & msg);
#endif


};

#endif
