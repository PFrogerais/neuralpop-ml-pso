template <typename THETA,typename F>
Link_Particle<THETA,F>::Link_Particle(void){
  alpha=0.45;
  sigma=0.1;
  gsl_rng_env_setup(); 
  this->r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(this->r,time(0)); 
}

template <typename THETA,typename F>
Link_Particle<THETA,F>::~Link_Particle(void){
  this->r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_free(this->r);
}



template <typename THETA,typename F>
Link_Particle<THETA,F>::Link_Particle(const int & N){
  this->Dimension = N;
  this->Speed.resize(N);
  this->Position.resize(N);
  this->BestPosition.resize(N);

  alpha=0.45;
  sigma=0.1;

  gsl_rng_env_setup(); 
  this->r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(this->r,time(0)); 
}

template <typename THETA>
vector<THETA> normalize(vector<THETA> V){
  THETA v = norm(V);
  vector<THETA> X;
  if (v != 0.)
    for(int i=0;i<V.size();i++)
      X.push_back(V[i] / v);
  else
    X.resize(V.size(),0.);
  return X;
}
template <typename THETA>
THETA norm(vector<THETA> V){
  THETA x=0.;
  for(int i=0;i<V.size();i++)
    x+=V[i]*V[i];
  return sqrt(x);
}


template <typename THETA,typename F>
void Link_Particle<THETA,F>::PositionUpdate(void){
  cout<<this->Dimension<<endl;
  vector<THETA> PositionOld=this->Position;
  vector<THETA>  Vn = normalize(this->Speed);
  vector<THETA> VB;

  for (int i=0;i<this->Dimension;i++)
    VB.push_back(this->BestInformedPosition[i]-this->Position[i]);
  vector<THETA> VBn= normalize(VB);


  vector<THETA> Vp(this->Dimension);
  for (int i=0;i<this->Dimension;i++)
    Vp[i]= alpha * Vn[i] + (1.-alpha) * VBn[i];

  if(norm(Vp)>0.)  
    Vp=normalize(Vp);
  else{
    Vp=Vn;
  }
  for (int i=0;i<this->Dimension;i++){
   THETA c=(THETA)gsl_ran_gaussian(this->r, sigma);
   Vp[i] +=c;
  }
  Vp=normalize(Vp);

  THETA gamma = alpha * norm(this->Speed) + (1.-alpha)* norm(VB);
  for (int i=0;i<this->Dimension;i++)
    this->Speed[i]=gamma*Vp[i];


  for(int i=0;i<this->Dimension;i++){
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
  this->Score=this->f->evaluate(this->Position);
  int k=0;
  while(!finite(this->Score)){
    for (int i=0;i<this->Dimension;i++)
      this->Position[i]=(PositionOld[i]+this->Position[i])/2.;
    this->Score=this->f->evaluate(this->Position);
    k++;
    if(k>10){
      this->Init();
      break;
    }
    
      
  }
    

  if(this->Score>this->BestScore){
    this->BestScore=this->Score;
    this->BestPosition=this->Position;
  }
}

template <typename THETA,typename F>
void Link_Particle<THETA,F>::SetAlpha(const float & a){
  alpha=a;
}
template <typename THETA,typename F>
void Link_Particle<THETA,F>::SetSigma(const float & s){
  sigma=s;
}
template <typename THETA,typename F>
void Link_Particle<THETA,F>::Load(ifstream &f){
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
  f>>this->alpha;
  f>>this->sigma;
}

template <typename THETA,typename F>
void Link_Particle<THETA,F>::Write(ofstream &f){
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
  f<<this->alpha<<endl;
  f<<this->sigma<<endl;
}
