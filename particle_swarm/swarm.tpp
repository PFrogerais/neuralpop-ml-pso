template <typename THETA, typename F >
Swarm<THETA,F >::Swarm(void)
{
      Size=0;
      Nb_Eval=0;
}

template <typename THETA, typename F >
void Swarm<THETA, F >::AddParticle(Particle<THETA,F> * P)
{
      Sw.push_back(P);
      Size++;
}
template <typename THETA, typename F >
void Swarm<THETA, F >::ClearParticle(void)
{
      Sw.clear();
      Size=0;
}


template <typename THETA, typename F >
void Swarm<THETA, F >::Init(const vector<THETA> & xmin,
			    const vector<THETA> & xmax,
			    ps_function<THETA,F> *func)
{
      int N=xmin.size();
      int i,k;
      for(i=0;i<Size;i++){
	    Sw[i]->SetDimension(N);
	    Sw[i]->Set_Seed(time(0)+i);
      }
  
#ifdef __MPI_USED
      MPI_SENDER sender;
      MPI_MESSAGE msg;
      func->mpi_write_msg(msg);
      sender.Send(INIT_TAG,msg,POINT_TO_POINT);
#endif

#ifndef __MPI_USED
      for (i=0;i<Size;i++){
	    Sw[i]->Init(xmin,xmax,func);
	    if (!isfinite(Sw[i]->Score))
		  i--;
      }
#endif

#ifdef __MPI_USED
      MPI_RECEIVER receiver;
      for (i=0;i<Size;i++){
	    Sw[i]->Init(xmin,xmax,func);
	    msg<<i;
	    msg<<Sw[i]->Position;
	    sender.Send(WORK_TAG,msg,FIND);
      }
      for (i=0;i<Size;i++){
	    receiver.Receive();
	    receiver.Msg>>k;
	    receiver.Msg>>Sw[k]->Score;
	    Sw[k]->BestScore=Sw[k]->Score;
	    if(!isfinite(Sw[k]->Score)){
		  Sw[k]->Init(xmin,xmax,func);
		  msg<<k;
		  msg<<Sw[k]->Position;
		  sender.Send(WORK_TAG,msg,FIND);
		  i--;
	    }
      }
#endif

      Nb_Eval=Size;
}
template < typename THETA, typename F >
void Swarm< THETA, F >::Update(void)
{
      int i,k;
      for(i=0;i<Size;i++)
	    Sw[i]->InformationUpdate();
#ifndef __MPI_USED
      for (i=0;i<Size;i++)
	    Sw[i]->PositionUpdate();
#endif
#ifdef __MPI_USED
      MPI_RECEIVER receiver;
      MPI_SENDER sender;
      MPI_MESSAGE msg;
      for (i=0;i<Size;i++){
	    Sw[i]->PositionUpdate();
	    msg<<i;
	    msg<<Sw[i]->Position;
	    sender.Send(WORK_TAG,msg,FIND);
      }
      for (i=0;i<Size;i++){
	    receiver.Receive();
	    receiver.Msg>>k;
	    receiver.Msg>>Sw[k]->Score;
      }
      MPI_Clean();
#endif

      Nb_Eval+=Size;

}

template <typename THETA, typename F >
Particle<THETA,F> * Swarm<THETA, F >::GetBestParticle()
{
      F scoreMax=Sw[0]->GetBestScore(),score;
      int i,k=0;
      for(i=1;i<Size;i++){
	    score=Sw[i]->GetBestScore();
	    if(score>scoreMax){
		  scoreMax=score;
		  k=i;
	    }
      }
      return (Sw[k]);
}
template < typename THETA, typename F >
double Swarm<THETA, F >::GetDeviation(void){
      double sig=0.;
      double m=0.;
      double gamma;
      F score;
      int i,k=0;
      for(int i=0;i<Size;i++){
	    score=Sw[i]->Score;
	    if(isfinite(score)){
		  m+=Sw[i]->Score;
		  k++;
	    }
      }
      m/=k;
      k=0;
      for(int i=0;i<Size;i++){
	    score=Sw[i]->Score;
	    if(isfinite(score)){
		  sig+=(Sw[i]->Score-m)*(Sw[i]->Score-m);
		  k++;
	    }
      }
      sig/=k;
      gamma = sqrt(sig)/fabs(m);
      return gamma;  
}

template < typename THETA, typename F >
void Swarm<THETA, F >::Save(const char* filename){
      ofstream f(filename);
      f<<Size<<endl;
      for(int i=0;i<Size;i++)
	    Sw[i]->Write(f);
      f.close();
}
template<typename THETA, typename F>
int Swarm<THETA,F>::Save(ofstream & file){
      int i;

      if(file){
	    file<<this->Size<<endl;
	    if(this->Size==0)
		  return 1;
	    for (i=0;i<this->Size;i++)
		  this->Sw[i]->Save(file);
      }
      else return 1;
  
      return 0;  
}

template<typename THETA, typename F>
int Swarm<THETA,F>::Load(ifstream & file){
      int i;
      int s;
      if(file){
	    file>>s;
	    if(this->Size!=s)
		  return 1;
	    for (i=0;i<this->Size;i++)
		  this->Sw[i]->Load(file);
      }
      else return 1;
  
      return 0;
}
template <typename THETA, typename F >
int Swarm< THETA, F >::Load(ifstream & file, ps_function<THETA,F> *func){
      int i;
      int s;
      if(file){
	    file>>s;
	    if(this->Size!=s)
		  return 1;
	    for (i=0;i<this->Size;i++)
		  this->Sw[i]->Load(file);
	    for(i=0;i<Size;i++)
		  Sw[i]->f=func;
#ifdef __MPI_USED
	    MPI_SENDER sender;
	    MPI_MESSAGE msg;
	    func->mpi_write_msg(msg);
	    sender.Send(INIT_TAG,msg,POINT_TO_POINT);
#endif
      }
      else return 1;

  
  
      return 0;
}
template <typename THETA, typename F >
double Swarm< THETA, F >::GetRay(void){
      vector<THETA> Center = barycentre();
      THETA MaxRay=vector_distance(Sw[0]->Position,Center);
      THETA d;
      int i;
      for (i=1;i<Size;i++){
	    d= vector_distance(Sw[i]->Position,Center);
	    if(d > MaxRay)
		  MaxRay=d  ;
      }
      return MaxRay;
}
template <typename THETA, typename F >
vector<THETA> Swarm< THETA, F >::barycentre(void){
      int D=Sw[0]->Position.size();
      vector<THETA> c(D);
      int i,j;
      for (i=0;i<D;i++){
	    c[i]=0.;
	    for (j=0;j<Size;j++)
		  c[i]+=Sw[j]->Position[i];
	    c[i]/=Size;
      }
      return c;
}

template <typename THETA>
THETA vector_distance(vector<THETA> X1,vector<THETA> X2){
      int N=X1.size();
      THETA l=0.;
      for (int i=0;i<N;i++)
	    l+=(X1[i]-X2[i])*(X1[i]-X2[i]);
      return sqrt(l);
}

template <typename T1, typename T2>
ostream & operator<<(ostream &f, const Swarm<T1,T2> &s){
      for(int i=0;i<s.Size;i++)
	    f<<*s.Sw[i]<<'\t'<<(s.Sw[i])->Score<<endl;
      return f;
}
