#ifndef _E_KALMAN__H
#define _E_KALMAN__H
#include "gaussian_nonlinear_model.h"
#include "filter.h"
#include "filter_tools.h"

template <typename V>
class Extended_Kalman_Filter : public Filter<V>
{
public:

      //      Gaussian_Nonlinear_Model *model;
      dcovector X;
      dgematrix R;
      double Likelihood;

      Extended_Kalman_Filter(void);
      Extended_Kalman_Filter(Gaussian_Nonlinear_Model *m);

      int  FilterUpdate(const vector<double> &Y);
      vector<V> ExpectedGet(void);
      void SetTheta(const vector<double> & t);
      double LikelihoodGet(void);
      void SetSeed(const int & s);
      void Init(void);
};


template <typename V>
Extended_Kalman_Filter<V>::Extended_Kalman_Filter(void)
{
      Likelihood=0.;
}


template <typename V>
Extended_Kalman_Filter<V>::Extended_Kalman_Filter(Gaussian_Nonlinear_Model  *m):
      Filter<V>::Filter(m)
{
      this->model=m;
      Init();
}


template <typename V>
int Extended_Kalman_Filter<V>::FilterUpdate(const vector<double> &Y)
{
      Gaussian_Nonlinear_Model  *m=dynamic_cast< Gaussian_Nonlinear_Model* >(this->model);
      dcovector Xkm1;
      dgematrix Rp;
      dsymatrix Qw=m->Qw;
      dsymatrix Qv=m->Qv;
      dcovector W(Qw.n);
      W.zero();
      dgematrix F;
      dgematrix G;
      dgematrix H;
      dgematrix Qi;
      dcovector I;
      dgematrix K;

      m->Get_Linear_Parameters(X,W,F,G,Xkm1);
      this->Xp=lapack_to_std(Xkm1);

      H=m->J_Observation_Function(Xkm1);  
      Rp = F * R * t(F) + G * (Qw * t(G));
  
      Qi =  H * (Rp * t(H)) + Qv;

      K = Rp* t(H) * i(Qi);
      I= (std_to_lapack(Y) - m->Observation_Function(Xkm1));
      X= Xkm1 + K * I;
      R= Rp - K * H * Rp;

      Likelihood += - 0.5 * I.l * log(_2_PI_) - 0.5 * log(det(Qi)) - 0.5 * CPPL::t(I) * CPPL::i(Qi) * I;

      return 0;
}


template <typename V>
vector<V> Extended_Kalman_Filter<V>::ExpectedGet(void)
{
      return lapack_to_std(X);
}

template <typename V>
void  Extended_Kalman_Filter<V>::SetTheta(const vector<double> & t)
{
      this->model->SetTheta(t);
}


template <typename V>
double  Extended_Kalman_Filter<V>::LikelihoodGet(void)
{
      return Likelihood;
}


template <typename V>
void  Extended_Kalman_Filter<V>::SetSeed(const int & s)
{
}


template <typename V>
void  Extended_Kalman_Filter<V>::Init(void){
            Gaussian_Nonlinear_Model  *m=dynamic_cast< Gaussian_Nonlinear_Model* >(this->model);
            m->Init();
	    X=m->X0;
	    R=m->R0;
	    Likelihood=0.;

}
#endif
