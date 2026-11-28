using namespace std;

template <typename THETA,typename F>
Particle<THETA,F>::Particle(ps_function<THETA,F> *func){
  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,time(0)); 
  f=func;
}

template <typename THETA,typename F>
Particle<THETA,F>::Particle(const vector<THETA> & xmin,
			    const vector<THETA> & xmax,
			    ps_function<THETA,F> *func){
  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,time(0)); 
  f=func;
  Xmin=xmin;
  Xmax=xmax;
  SetDimension(xmin.size());
}

template <typename THETA,typename F>
Particle<THETA,F>::Particle(void){
  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,time(0)); 
}

template <typename THETA,typename F>
Particle<THETA,F>::~Particle(void){ 
   gsl_rng_free(r);
}

template <typename THETA,typename F>
Particle<THETA,F>::Particle(const int & N){
  Dimension = N;
  Speed.resize(N);
  Position.resize(N);
  BestPosition.resize(N);
  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,time(0)); 
}

template <typename THETA,typename F>
  void Particle<THETA,F>::Set_Seed(const int &seed)
{
  gsl_rng_set(r,seed); 
}

template <typename THETA,typename F>
void Particle<THETA,F>::Init(const vector<THETA> & xmin,
			     const vector<THETA> & xmax, 
			     ps_function<THETA,F> *func){
  Xmin=xmin;
  Xmax=xmax;
  SetDimension(xmin.size());
  f=func;
  Init();
}


template <typename THETA,typename F>
void Particle<THETA,F>::Init(void){


  for(int i=0;i<Dimension;i++)
    Position[i]=(THETA)(gsl_ran_flat( r , (double)Xmin[i] , (double) Xmax[i] )); 
  
#ifndef __MPI_USED
  Score=f->evaluate(Position);
  BestScore=Score;
#endif
  
  
  for(int i=0;i<Dimension;i++)
    Speed[i]=(THETA)(gsl_ran_flat( r , 0.0 ,1.0 ) -0.5)*(Xmax[i]-Xmin[i]); 
  BestPosition=Position;
}


template <typename THETA,typename F>
void Particle<THETA,F>::Init(const vector<THETA> & InitPosition,
			     const vector<THETA> & xmin, 
			     const vector<THETA> &xmax,
			     ps_function<THETA,F> *func)
{

  Xmin=xmin;
  Xmax=xmax;
  SetDimension(xmin.size());
  f=func;
  Position=InitPosition;

#ifdef __MPI_USED
    mpi_evaluation();
#endif
#ifndef __MPI_USED
    Score=f->evaluate(Position);
#endif
    for(int i=0;i<Dimension;i++){
      Speed[i]=((THETA)gsl_ran_flat( r , 0.0 ,1.0 )-0.5)*(Xmax[i]-Xmin[i]);
    }

    BestPosition=Position;
    BestScore=Score;
}

template <typename THETA,typename F>
vector<THETA> Particle<THETA,F>::GetBestPosition(void){
   return BestPosition;
}

template <typename THETA,typename F>
vector<THETA> Particle<THETA,F>::GetPosition(void){
  return Position;
}

template <typename THETA,typename F>
F Particle<THETA,F>::GetBestScore(void){
  return BestScore;
}


template <typename THETA,typename F>
void Particle<THETA,F>::SetDimension(const int & dim){
  Dimension=dim;
  Speed.resize(dim);
  Position.resize(dim);
  BestPosition.resize(dim);
  BestInformedPosition.resize(dim);
  Xmin.resize(dim);
  Xmax.resize(dim);
}

template <typename THETA,typename F>
int Particle<THETA,F>::GetDimension(void){
  return Dimension;
}

template <typename THETA,typename F>
void Particle<THETA,F>::AddAnAdvisor(Particle<THETA,F> *AnAdvisor){
  Advisors.push_back(AnAdvisor);
}

template <typename THETA,typename F>
void Particle<THETA,F>::ClearAdvisor(void){
  Advisors.clear();
}

template <typename THETA,typename F>
void Particle<THETA,F>::InformationUpdate(void){
  if (isfinite(Score)){  
    if(Score>BestScore){
      BestScore=Score;
      BestPosition=Position;
    }
  }
  F score,score_max ;
  int SizeAdv=this->Advisors.size();
  score_max=this->Advisors[0]->GetBestScore();

  int k=0,i;
  for(i=0;i<SizeAdv;i++){
    score=this->Advisors[i]->GetBestScore();
    if(score>score_max){
      score_max=score;
      k=i;
    }
  }
  this->BestInformedScore=score_max;
  this->BestInformedPosition=this->Advisors[k]->GetBestPosition();
}


template <typename T1, typename T2>
ostream & operator<<(ostream &f, const Particle<T1,T2> &p){
  for(int i=0;i<p.Dimension;i++)
    f<<p.Position[i]<<'\t';
  return f;
}
