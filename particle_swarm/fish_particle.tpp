template <typename THETA, typename F>
Fish_Particle<THETA,F>::Fish_Particle(void):Particle<THETA,F>::Particle(){
  quality=NEW;
  phi=2.07;
  delta=0.;
  it=0;
  fitness=3;
}

template <typename THETA, typename F>
Fish_Particle<THETA,F>::Fish_Particle(const int & N):Particle<THETA,F>::Particle(N){
  quality=NEW;
  phi=2.07;
  delta=0.;
  it=0;
  fitness=3;
}

template <typename THETA, typename F>
void Fish_Particle<THETA,F>::AddAnAdvisor(Fish_Particle<THETA,F> *AnAdvisor){
  this->Advisors.push_back(AnAdvisor);
  AnAdvisor->Advised.push_back(this);
}

template <typename THETA, typename F>
void Fish_Particle<THETA,F>::PositionUpdate(void){
  it++;
  vector<THETA> PositionOld=this->Position;
  F old_score=this->Score;
  fitness=NEW;

  //cout<<"fit ="<<fitness<<endl;
  if(fitness<1)
    quality=NEW;
  switch(fitness){
  case EXCELLENT :
    gaussian_update();
    break;
  case GOOD :
    noisy_pivot_update();
    break;
  case NEUTRAL :
    pivot_update();
    break;
  case NEW :
    new_update();
    break;
  case CONFINED:
    blind_update();
  default :
    break;
  }
//   if(vector_distance(PositionOld,this->Position)<1e-6)
//     blind_update();
  delta=this->Score;
  this->Score=this->f->evaluate(this->Position);
  if(this->Score>(this->BestScore)){
    this->BestScore=this->Score;
    this->BestPosition=this->Position;
  }
  if(this->Score>old_score){
    if(fitness<2)
      fitness++;
  }
  else{
    if(fitness>0)
      fitness--;
  }
}
template <typename THETA, typename F>
void    Fish_Particle<THETA,F>::blind_update(void){
  int i;
  gsl_rng_env_setup(); 
  gsl_rng * r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,rand());
  cout<<"blind !"<<endl;
  THETA sigma = 5.;
  for(int i=0;i<this->Dimension;i++){
    this->Position[i]+=(THETA)gsl_ran_gaussian(r,sigma);
    
    if(this->Position[i]>this->Xmax[i]){
      this->Position[i]=this->Xmax[i];
      this->Speed[i]=0;
    }

    if(this->Position[i]<this->Xmin[i]){
      this->Position[i]=this->Xmin[i];
      this->Speed[i]=0;
    }
  }
}


template <typename THETA, typename F>
void Fish_Particle<THETA,F>::new_update(void){
  THETA c1=1./(phi-1.+sqrt(phi*phi-2.*phi));
  THETA cmax=phi*c1;
  vector<THETA> PositionOld=this->Position;

  for(int i=0;i<this->Dimension;i++){

    THETA a1=(THETA)gsl_ran_flat( this->r , 0. ,cmax );
    THETA a2=(THETA)gsl_ran_flat( this->r , 0. ,cmax );

    this->Speed[i]=c1* this->Speed[i] +                                      // its current speed
      a1 * (this->BestPosition[i] - this->Position[i]) +          // towards its best encountred position
      a2 * (this->BestInformedPosition[i] - this->Position[i]);  // towards its bes informed postion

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
}
template <typename THETA, typename F>
void Fish_Particle<THETA,F>::pivot_update(void){
  F c2=.5,c3=0.;
  pivot_weight(this->BestScore,this->BestInformedScore,c2,c3);

  THETA rayon = vector_distance(this->BestPosition,this->BestInformedPosition);
  vector<THETA> G(this->Dimension);
  vector<THETA> P(this->Dimension);

  ran_sphere(P,rayon,this->r);
  ran_sphere(G,rayon,this->r);
  for(int i=0;i<this->Dimension;i++){

    this->Position[i] = c2 * (this->BestPosition[i] + P[i]) +
      c3 * (this->BestInformedPosition[i] +G[i]);

    if(this->Position[i]>this->Xmax[i])
      this->Position[i]=this->Xmax[i];

    if(this->Position[i]<this->Xmin[i])
      this->Position[i]=this->Xmin[i];
  }
}

template <typename THETA, typename F>
void Fish_Particle<THETA,F>::noisy_pivot_update(void){
  pivot_update();

  gsl_rng_env_setup(); 
  gsl_rng * r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,rand());
  THETA sigma = (this->BestScore-this->BestInformedScore)/
    (this->BestScore+this->BestInformedScore);
  THETA b=(THETA)gsl_ran_gaussian(r,sigma);

  for(int i=0;i<this->Dimension;i++)
    this->Position[i]=(1+b)*this->Position[i];
}

template <typename THETA, typename F>
void Fish_Particle<THETA,F>::gaussian_update(void){
  F c2,c3;
  pivot_weight(this->BestScore,this->BestInformedScore,c2,c3);
  THETA rayon = vector_distance(this->BestPosition,this->BestInformedPosition);

  vector<THETA> G(this->Dimension);
  vector<THETA> P(this->Dimension);
  ran_gaussian_isotrope(P,rayon,this->r);
  ran_gaussian_isotrope(G,rayon,this->r);

  for(int i=0;i<this->Dimension;i++){
    this->Position[i] = c2 * (this->BestPosition[i] + P[i]) +
      c3 * (this->BestInformedPosition[i] +G[i]);

    if(this->Position[i]>this->Xmax[i])
      this->Position[i]=this->Xmax[i];
    
    if(this->Position[i]<this->Xmin[i])
      this->Position[i]=this->Xmin[i];
  }
}

template <typename THETA,typename F>
void Fish_Particle<THETA,F>::InformationUpdate(void){
  F score ;
  int SizeAdv=this->Advisors.size();
  score=this->Advisors[0]->GetBestScore();
  for(int i=0;i<SizeAdv;i++){
    if(score>this->Advisors[i]->GetBestScore()){
      this->BestInformedScore=this->Advisors[i]->GetBestScore();
      this->BestInformedPosition=this->Advisors[i]->GetBestPosition();
      score=this->Advisors[i]->GetBestScore();
    } 
  }
}

template<typename THETA>
void ran_sphere(vector<THETA> &X, const THETA R,gsl_rng * r){

  int N=X.size();
  THETA l=0.;
  for(int i=0;i<N;i++){
    X[i]=(THETA)gsl_ran_gaussian(r,1.);
    l+=X[i]*X[i];
  }

  l=sqrt(l);
  THETA ry;
  ry=(THETA)gsl_ran_flat(r,0.,1.);
  ry=pow(ry,(1./(THETA)N));

  for(int i=0;i<N;i++)
    X[i]*=ry*R/l;
}

template<typename THETA>
void ran_gaussian_isotrope(vector<THETA> &X, const THETA R,gsl_rng * r){

  int N=X.size();
  THETA l=0.;
  for(int i=0;i<N;i++){
    X[i]=(THETA)gsl_ran_gaussian(r,1.);
    l+=X[i]*X[i];
  }

  l=sqrt(l);
  THETA ry;
  ry=(THETA)gsl_ran_gaussian(r,2.);
  ry=fabs(ry);
  ry=pow(ry,((THETA)1.)/((THETA)N));
  for(int i=0;i<N;i++){
    X[i]*=ry*R/l;
  }
}

template<typename THETA,typename F>
void pivot_weight(const F & BestScore,const F & BestInformedScore,THETA &c2, THETA &c3){
  bool c=(BestScore > 0)^(BestInformedScore > 0);
  if(c){
    if  (BestScore < 0){
      cout<<"BestScore = "<<BestScore<<endl;
      cout<<"BestInformedScore = "<<BestInformedScore<<endl;
      c2=-BestScore/(-BestScore+BestInformedScore);
      c3=BestInformedScore/(-BestScore+BestInformedScore);
    }
    if  (BestScore > 0){
      cout<<"BestScore = "<<BestScore<<endl;
      cout<<"BestInformedScore = "<<BestInformedScore<<endl;
      c2=BestScore/(BestScore-BestInformedScore);
      c3=-BestInformedScore/(BestScore-BestInformedScore);
    }
  }
  else{
    if  (BestScore < 0){
      c2=BestInformedScore/(BestScore+BestInformedScore);
      c3=BestScore/(BestScore+BestInformedScore);
    }
    if  (BestScore > 0){
      c2=BestScore/(BestScore+BestInformedScore);
      c3=BestInformedScore/(BestScore+BestInformedScore);
    }
  }

}


template <typename THETA,typename F>
int Fish_Particle<THETA,F>::Load(ifstream &f){
}
template <typename THETA,typename F>
int Fish_Particle<THETA,F>::Save(ofstream &f){
}

