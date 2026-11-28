
template<typename THETA,typename F>
Ring_Swarm<THETA,F>::  Ring_Swarm(void):Swarm<THETA,F>::Swarm(){
}
template<typename THETA, typename F>
void  Ring_Swarm<THETA,F>::Link(void){
  int i;
  int N=(int)((this->Size)/Nl);
  for(i=0;i<this->Size;i++)
    this->Sw[i]->ClearAdvisor();

  for (i=0;i<N-1;i++)
    this->Sw[i]->AddAnAdvisor(this->Sw[i+1]);
  this->Sw[i]->AddAnAdvisor(this->Sw[0]);
  for (i=N;i<this->Size-1;i++)
    this->Sw[i]->AddAnAdvisor(this->Sw[i+1]);
  this->Sw[i]->AddAnAdvisor(this->Sw[N]);

}

