#include "vn_swarm.h"

template<typename THETA, typename F>
VN_Swarm<THETA,F>::VN_Swarm(void):Swarm<THETA,F>::Swarm()
{
}

template<typename THETA, typename F>
void VN_Swarm<THETA,F>::Link(void){
  int i,j;
  int N;
  for (i=0;i<Swarm<THETA,F>::Size;i++)
    Swarm<THETA,F>::Sw[i]->ClearAdvisor();
  if(!(Swarm<THETA,F>::Size%3)){
    N=(int)(Swarm<THETA,F>::Size/3.);
    
    Swarm<THETA,F>::Sw[0]->AddAnAdvisor(Swarm<THETA,F>::Sw[N-1]);
    Swarm<THETA,F>::Sw[0]->AddAnAdvisor(Swarm<THETA,F>::Sw[N]);
    Swarm<THETA,F>::Sw[0]->AddAnAdvisor(Swarm<THETA,F>::Sw[1]);
    Swarm<THETA,F>::Sw[0]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N]);
    
    for (i=1;i<N;i++){
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i+1]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i-1]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N+i]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[N+i]);
    }
    Swarm<THETA,F>::Sw[N]->AddAnAdvisor(Swarm<THETA,F>::Sw[0]);
    Swarm<THETA,F>::Sw[N]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N]);
    Swarm<THETA,F>::Sw[N]->AddAnAdvisor(Swarm<THETA,F>::Sw[N+1]);
    Swarm<THETA,F>::Sw[N]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N-1]);
    
    for (i=N+1;i<2*N;i++){
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i+1]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i-1]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i-N]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i+N]);
    }
    
    Swarm<THETA,F>::Sw[2*N]->AddAnAdvisor(Swarm<THETA,F>::Sw[0]);
    Swarm<THETA,F>::Sw[2*N]->AddAnAdvisor(Swarm<THETA,F>::Sw[N]);
    Swarm<THETA,F>::Sw[2*N]->AddAnAdvisor(Swarm<THETA,F>::Sw[3*N-1]);
    Swarm<THETA,F>::Sw[2*N]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N+1]);
    for (i=2*N+1;i<3*N-1;i++){
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i+1]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i-1]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i-N]);
      Swarm<THETA,F>::Sw[i]->AddAnAdvisor(Swarm<THETA,F>::Sw[i-2*N]);
    }
    Swarm<THETA,F>::Sw[3*N-1]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N-1]);
    Swarm<THETA,F>::Sw[3*N-1]->AddAnAdvisor(Swarm<THETA,F>::Sw[N-1]);
    Swarm<THETA,F>::Sw[3*N-1]->AddAnAdvisor(Swarm<THETA,F>::Sw[3*N-2]);
    Swarm<THETA,F>::Sw[3*N-1]->AddAnAdvisor(Swarm<THETA,F>::Sw[2*N]);

  }else {cout<< "pb Size not divisble by 3"<<endl;}
}
