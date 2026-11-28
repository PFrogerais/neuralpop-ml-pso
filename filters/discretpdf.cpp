template<typename V,typename W>
DiscretPDF<V,W>::DiscretPDF(const vector<WeightedSample<V,W> > & C)
{
  cloud=C;
  Size=C.size();
  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,time(0)); 
}

template<typename V,typename W>
DiscretPDF<V,W>::DiscretPDF(void)
{
  Size=0;
  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus);
  gsl_rng_set(r,time(0)); 
}

template<typename V,typename W>
void DiscretPDF<V,W>::WeightedSampleSet(const vector<WeightedSample <V,W> > & C)
{
  cloud=C;
  Size=C.size();
}

template<typename V,typename W>
vector<WeightedSample<V,W> > DiscretPDF<V,W>::Draw(const int & Nsample,
						   const int & c)
{
  vector<WeightedSample<V,W> > X(Nsample); 
  double *weights=new double[Size];
  gsl_ran_discrete_t * g;
  for(int i=0;i<Size;i++)
    weights[i]=(double)cloud[i].Weight;
  g=gsl_ran_discrete_preproc(Size,weights);
  int k;
  int N=cloud[0].Value.size();
  
  dcovector Xp(N); 
  dgematrix Rp(N,N);
  dcovector Xm(N);
  dsymatrix R(N);
  V h;
  V Neff;
  V sum;
  bool flag;
  switch(c){
  case  NORMAL :
    for (int i=0;i<Nsample;i++){
      k=gsl_ran_discrete(r,g);
      X[i].Value=(cloud[k].Value);
    }
    break;
  case REGULARIZED :
    Xm.zero();
    for (int i=0;i<Size;i++)
      Xm+=weights[i]*std_to_lapack(cloud[i].Value);
    Rp.zero();
    for (int i=0;i<Size;i++){
      Xp=std_to_lapack(cloud[i].Value);
      Rp+=weights[i]*(Xp-Xm) * t(Xp - Xm);
    }
    R.zero();
    for (int i=0;i<N;i++)
      for(int j=i;j<N;j++)
	R(j,i)=Rp(j,i);
    //R.identity();
    sum=0.;
    for(int i=0;i<Size;i++){  // calculate the effective size
      sum+=weights[i]*weights[i];
    }
    Neff=1/sum;
    h=pow(4./(2.+N),1./(N+4)) * pow(Neff,-1./(N+4));
    for (int i=0;i<Nsample;i++){
      Xp.zero();
      k=gsl_ran_discrete(r,g);
      multivariate_normal_draw(Xp,r,R);
      Xp*=h/1.5;
      Xp+=std_to_lapack(cloud[k].Value);
      X[i].Value=lapack_to_std(Xp);
    }
    break;    

  case GAUSSIAN :

    Xm.zero();
    for (int i=0;i<Size;i++)
      Xm+=weights[i]*std_to_lapack(cloud[i].Value);

    Rp.identity();
    Rp*=1e-15;
    for (int i=0;i<Size;i++){
      Xp=std_to_lapack(cloud[i].Value);
      Rp+=weights[i]*(Xp-Xm) * t(Xp - Xm);
    }    
    for (int i=0;i<N;i++)
      for(int j=0;j<i+1;j++)
	R(j,i)=Rp(j,i);
    for (int i=0;i<Nsample;i++){
      multivariate_normal_draw(Xp,r,R);
      Xp+=Xm;
      X[i].Value = lapack_to_std(Xp);
    }

    break;    

  }
  delete[] weights;
  gsl_ran_discrete_free(g);
  return X;
}

template<typename V,typename W>
DiscretPDF<V,W>::~DiscretPDF(void){
  gsl_rng_free(r);
}
template<typename V,typename W>
void  DiscretPDF<V,W>::SetSeed(const int &s){
  gsl_rng_set(r,s); 
}
