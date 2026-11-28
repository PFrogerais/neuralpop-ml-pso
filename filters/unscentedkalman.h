#ifndef __UKF__FILTER
#define __UKF__FILTER

#include "gaussian_nonlinear_model.h"
#include "filter.h"
/** \file unscentedkalman.h
 * \brief  this is the unscented kalman filter
 *
 * for more information see Julier Uhlmann
 */

/** \brief this is an unscented kalman filter
 * You can use it to estimate the hidden state of 
 * a system only with a observation of the system
 * discribed in system.h and system.cpp.
 */
class UnscentedKalman : public Filter<double>
{
      /** \brief a scaled parameter*/
      dgematrix sqrt_Qw;
      dgematrix sqrt_Qv;

      vector<dcovector> sX;
      vector<dcovector> sW;
      vector<dcovector> sY;

      double w_0;
      double w_0c;
      double w;    

      double Likelihood;
public :
  
      float alpha ;

      /** \brief State estimation at k given Y(1:k)*/
      dcovector X;
      /** \brief Covaraince of the state estimation*/
      dgematrix Pxx;

      /** \brief constructor 
       * initialisation of the unscented kalman filter :
       */
      UnscentedKalman(Gaussian_Nonlinear_Model * model);
      /** \brief constructor 
       * initialisation of the unscented kalman filter :
       \param model The model
       \param a Coeff of the dispesrion of sigma point
       */
      UnscentedKalman(Gaussian_Nonlinear_Model * model, const double & a);

      void Init(void);
      void SP_Init(void);
      /** \brief Update of the filter
       *\param Y observation data
       */
      int FilterUpdate(const dcovector &Y);
      int   FilterUpdate(const vector<double> &Y);
      vector<double> ExpectedGet(void);
      double LikelihoodGet(void);
      void SetSeed(const int & s);



      int U_Cov(const vector<dcovector> &sP1, const dcovector &m1,
		const vector<dcovector> &sP2, const dcovector &m2,
		dgematrix & cov);
      int U_Mean(const vector<dcovector> &sP, 
		 dcovector & mean);

      virtual int Save(ofstream &file);
      virtual int Load(ifstream &file);

};
dcovector get_column(const dgematrix &M, 
		     const int & k);
#endif
