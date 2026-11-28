#ifndef GAUSS__LIN__MODEL
#define GAUSS__LIN__MODEL
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include "gaussian_nonlinear_model.h"
#include "filter_tools.h"
using namespace std;
using namespace CPPL;
/**\brief Gaussian Linear Model : 
 * The state : X(k) = F X(k-1) + f + G * Wk
 * The Observation Y(k) = H X(k) + h + V
 */
class Gaussian_Linear_Model:public Gaussian_NonLinear_Model
{
 public:
  dgematrix F;
  dgematrix G;
  dgematrix H;
  dcovector f;
  dcovector h;

  Gaussian_Linear_Model(void);
  dcovector State_Function(const dcovector& X, const dcovector& W);
  dcovector Observation_Function(const dcovector&  X);
  vector<double> DrawOptimal(const vector<double> & Yk,const vector<double> & Xkm1){cout<<"not yet implemented"<<endl;};
  long double ObsOptimalDensity(const vector<double> & Yk, const vector<double> &Xkm1){cout<<"not yet implemented"<<endl;};
};

#endif

