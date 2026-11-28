#include "lbest_swarm.h"

template<typename THETA, typename F>
Lbest_Swarm<THETA,F>::Lbest_Swarm(void):Swarm<THETA,F>(){

}

template<typename THETA, typename F>
void Lbest_Swarm<THETA,F>::Link(void){
  int i;

  for (i=0;i<Swarm<THETA,F>::Size-1;i++){
    Swarm<THETA,F>::Sw[i]->ClearAdvisor();
    Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i+1]);
  }
  Swarm<THETA,F>::Sw[i]->ClearAdvisor();
  Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[0]);
}
