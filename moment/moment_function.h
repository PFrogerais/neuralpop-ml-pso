#include <vector>
#include <math.h>
#include "function.h"
#include "hippocamp_model.h"

/**\file moment_function.h
 *\brief describe the calcul of the moment function for PSO
 */

#ifndef M_FUNCTION
#define M_FUNCTION

#define SizeFFT 256

#define SWAPS(a,b) tempr=(a);(a)=(b);(b)=tempr
#define WINDOW(j,a,b) (1.0-fabs((((j)-1)-(a))*(b))) /* Bartlett */

using namespace std;

/**\brief the l_function class
 */
class m_function : public ps_function<double,double>
{
      double*      _theta_first;
      
public:
      
      vector<double *> Theta;
      
      vector<double> F_Obs;
      /**\brief the number of simulation  for average estimated Feature
       */
      int N;

      /**\brief the length of the observation
       */
      int T;

      /**\brief the model to simulate
       */
      Hippocamp *hip; 
      SRK4_CD_Model *srk4;

      m_function(void);
      ~m_function(void);

      m_function(const vector<vector<double> >& Observation, Hippocamp *hip,double   *_first);

      /**\brief the other constructor whith a parameter
       *\param Observation the Observation vector
       *\param  f the surech factor
       *\param NbS the number of particle in the SISR
       */
      m_function(const vector<vector<double> >& Observation, Hippocamp *hip);

      /**\brief return the value of f(Position)
       *\param Position a value in the Position Space
       */
      double evaluate(const vector<double> & Position);
      /**\brief evaluate feature vector of a signal
       */

      vector<double> FeatureEval(const vector<vector<double> > &S);
      void SetObservation(const vector<vector<double> > & Y);
      void SetTheta(const vector<double> & T);
      void UParamAdd(double *p);
      void UParamDel(double *p);
      void UParamClear(void);

      /** \brief save parameters (not data Y) in the file stream
       *\param file the stream 
       */

      int Save(ofstream & file);
      /** \brief load parameters from the file stream
       *\param file the stream 
       */
      int Load(ifstream & file);

#ifdef __MPI_USED
      /**\brief write a message for MPI Communication
       *\param msg a MPI message
       */
      void   mpi_write_msg(MPI_MESSAGE & msg);
      /**\brief read a message 
       *\param msg a MPI message to read
       */
      void   mpi_read_msg(MPI_MESSAGE & msg);
#endif

};

void four1(double *data, unsigned long nn, int isign);
void spctrm(const vector<double> &input,  vector<double> & p, int m, int k, int ovrlap);
#endif
