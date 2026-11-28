template <typename THETA,typename F>
PSO_Particle<THETA,F>::PSO_Particle(ps_function<THETA,F> *func):Particle<THETA,F>::Particle(func){
  phi=2.07;
}
template <typename THETA,typename F>
PSO_Particle<THETA,F>::PSO_Particle(void):Particle<THETA,F>::Particle(){
  phi=2.07;
}

template <typename THETA,typename F>
PSO_Particle<THETA,F>::PSO_Particle(const vector<THETA> & xmin,
				    const vector<THETA> & xmax,
				    ps_function<THETA,F> *func):Particle<THETA,F>::Particle(xmin,xmax,func){
  phi=2.07;
}

template <typename THETA,typename F>
PSO_Particle<THETA,F>::~PSO_Particle(void){
}


template <typename THETA,typename F>
PSO_Particle<THETA,F>::PSO_Particle(const int & N):Particle<THETA,F>::Particle(N){
  phi=2.07;
}


template <typename THETA,typename F>
void PSO_Particle<THETA,F>::PositionUpdate(void){

  THETA c1=1./(phi-1.+sqrt(phi*phi-2.*phi));
  THETA cmax=phi*c1;
  vector<THETA> PositionOld=this->Position;
  for(int i=0;i<this->Dimension;i++){

    THETA a1=(THETA)gsl_ran_flat( this->r , 0. ,cmax );

    THETA a2=(THETA)gsl_ran_flat( this->r , 0. ,cmax );

    this->Speed[i]=c1* this->Speed[i] +                                      // its current speed
      a1 * (this->BestPosition[i] - this->Position[i]) +         // towards its best encountred position
      a2 * (this->BestInformedPosition[i] - this->Position[i]);   // towards its best informed postion

    this->Position[i]+=this->Speed[i];

    if(this->Position[i]>this->Xmax[i]){
      this->Position[i]=this->Xmax[i];
      this->Speed[i]=0;
    }

    if(this->Position[i]<this->Xmin[i]){
      this->Position[i]=this->Xmin[i];
      this->Speed[i]=0;
    }

  }

#ifndef __MPI_USED
  this->Score=this->f->evaluate(this->Position);
#endif
}

template <typename THETA,typename F>
int PSO_Particle<THETA,F>::Load(ifstream &f){
  f>>this->Dimension;
  this->SetDimension(this->Dimension);
  for(int i=0;i<this->Dimension;i++)
    f>>this->Position[i];
  for(int i=0;i<this->Dimension;i++)
    f>>this->BestPosition[i];
  for(int i=0;i<this->Dimension;i++)
    f>>this->BestInformedPosition[i];
  for(int i=0;i<this->Dimension;i++)
    f>>this->Speed[i];
  f>>this->Score;
  f>>this->BestScore;
  f>>this->BestInformedScore;
  for(int i=0;i<this->Dimension;i++)
    f>>this->Xmin[i];
  for(int i=0;i<this->Dimension;i++)
    f>>this->Xmax[i];
  f>>this->phi;
  return 0;
}
template <typename THETA,typename F>
int PSO_Particle<THETA,F>::Save(ofstream &f){
  f<<this->Dimension<<endl;
  for(int i=0;i<this->Dimension;i++)
    f<<this->Position[i]<<endl;
  for(int i=0;i<this->Dimension;i++)
    f<<this->BestPosition[i]<<endl;
  for(int i=0;i<this->Dimension;i++)
    f<<this->BestInformedPosition[i]<<endl;
  for(int i=0;i<this->Dimension;i++)
    f<<this->Speed[i]<<endl;
  f<<this->Score<<endl;
  f<<this->BestScore<<endl;
  f<<this->BestInformedScore<<endl;
  for(int i=0;i<this->Dimension;i++)
    f<<this->Xmin[i]<<endl;
  for(int i=0;i<this->Dimension;i++)
    f<<this->Xmax[i]<<endl;
  f<<this->phi<<endl;
  return 0;
}
