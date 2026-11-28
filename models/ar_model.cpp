#include "ar_model.h"
AR_Model::AR_Model(void):Gaussian_Linear_Model(){
  F.resize(1,1);
  F(0,0)=0.8;

  G.resize(1,1);
  G(0,0)=1.;

  H.resize(1,1);
  H(0,0)=1.;
  
  f.resize(1);
  f.zero();
  
  h.resize(1);
  h.zero();

  Qw.resize(1);
  Qw(0,0)=0.2;

  Qv.resize(1);
  Qv(0,0)=0.05;

  R0.resize(1);
  R0(0,0)=0.2;
  
  X0.resize(1);
  X0(0)=0.;
}
