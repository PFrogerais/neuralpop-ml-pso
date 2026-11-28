#include "gaussian_linear_model.h"
Gaussian_Linear_Model::Gaussian_Linear_Model(void):Gaussian_NonLinear_Model::Gaussian_NonLinear_Model(){
}

dcovector Gaussian_Linear_Model::State_Function(const dcovector& X, const dcovector& W){
  dcovector Xp1=(F*X + f + G * W);
  return Xp1; 
}
dcovector Gaussian_Linear_Model::Observation_Function(const dcovector& X){
  dcovector Y=(H*X + h );
  return Y;
}
