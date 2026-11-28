#ifndef KALMAN__H
#define KALMAN__H
#include "gaussian_linear_model.h"

template <typename V>
class Kalman_Filter{
public:
  Gaussian_Linear_Model *model;
  dcovector X;
  dsymatrix R;
  Kalman_Filter(void);
  Kalman_Filter(Gaussian_Linear_Model *m);
  void  FilterUpdate(vector<double> Y);
  vector<V> ExpectedValueGet(void);
};
template <typename V>
Kalman_Filter<V>::Kalman_Filter(void){
}
template <typename V>
Kalman_Filter<V>::Kalman_Filter(Gaussian_Linear_Model *m){
  model=m;
  X=m->X0;
  R=m->R0;
}
template <typename V>
void Kalman_Filter<V>::FilterUpdate(vector<double> Y){
  //prediction
  dcovector Xp;
  dgematrix Rp;
  Xp=model->F*X + model->f;
  Rp=model->F*R*t(model->F) + model->G * model->Qw * t(model->G);

  dgematrix K = R*model->H* i(model->H * R * t(model->H) + model->Qv);
  X= Xp+ K* (std_to_lapack(Y) - model->H*(Xp + model->h));
  Rp= (Rp - K * model->H* Rp);
  for (int i=0;i<Rp.n;i++)
    for(int j=0;j<i+1;j++)
      R(i,j)=Rp(i,j);

}
template <typename V>
vector<V> Kalman_Filter<V>::ExpectedValueGet(void){
  return lapack_to_std(X);
}

#endif
