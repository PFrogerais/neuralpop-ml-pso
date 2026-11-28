template< typename V, typename W>
SISRfilter<V,W>::SISRfilter(void)
{
      Rc=1.0;  // always resampling
      Likelihood=0.0;
      NbSample=0;
      seed=time(0);
      Sys=NULL;
      scheme=NORMAL;
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);
      gsl_rng_set(r,time(0)); 

}

template< typename V, typename W>
SISRfilter<V,W>::SISRfilter(const int & Ns, const double &rc, const int &se, SI_Sampler<V,W>* s)
{
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);

      this->model=s->model;
      Rc=rc;  // always resampling
      Likelihood=0.0;
      NbSample=Ns;
      Sys=s;
      seed=se;

      Init();

      scheme=NORMAL;
}
               

template< typename V, typename W>
SISRfilter<V,W>::SISRfilter(const int & Ns,      // number of sample
			    SI_Sampler<V,W> *s)
{
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);

      this->model=s->model;

      NbSample=Ns;
      Sys=s;
      seed=time(0);

      Init();

      Rc=1.0;  // always resampling
      scheme=NORMAL;

}


template< typename V, typename W>
SISRfilter<V,W>::SISRfilter(const int & Ns,      // number of sample
			    SI_Sampler<V,W> *s,
			    const vector<V> & Y)
{
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);

      this->model=s->model;
      NbSample=Ns;
      Sys=s;
      seed=time(0);
      Init();
      Rc=1.0;  // always resampling
      scheme=NORMAL;
}


template< typename V, typename W>
SISRfilter<V,W>::SISRfilter(const int & Ns,      
			    SI_Sampler<V,W> *s,
			    const vector<V>  & Y,
			    const vector<V> & X0)
{
      this->model=s->model;
      Likelihood=0.0;
      NbSample=Ns;
      Sys=s;
      cloud.resize(Ns);
      for(int i=0;i<NbSample; i++){
	    cloud[i].Value=X0;
	    cloud[i].Weight = 1/(double)NbSample; // set all weights to 1/Nbsample
      }
      cloud_km1=cloud;
      Rc=0.;  // always resampling
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);
      gsl_rng_set(r,0);   
      SetSeed(0);

}


template<typename V,typename W>
SISRfilter<V,W>::~SISRfilter(void)
{
      gsl_rng_free(r);
}

template< typename V, typename W>
void SISRfilter<V,W>::Init(void)
{        
      this->model->Init();
      Sys->SetSeed(seed);
      gsl_rng_set(r,seed);   
      cloud = Sys->DrawInitCloud(NbSample);
      cloud_km1 = cloud;
      Likelihood=0.0;
}



template< typename V, typename W>
int SISRfilter<V,W>::FilterUpdate(const vector<V> & Yk)
{
      W sum;
      
      // mutation :
      
      cloud=Sys->Draw(Yk,cloud_km1);

      // ponderation
      Likelihood+=log(Sys->Weight(cloud,Yk,cloud_km1)); 
      
      sum=0.;
      for(int i=0;i<NbSample;i++)
	    sum+=cloud[i].Weight;
      
      if(sum!=(W)0.)
	    for(int i=0;i<NbSample;i++)
		  cloud[i].Weight=cloud[i].Weight/sum;
      else
	    return 1;

      sum=0.;
      for(int i=0;i<NbSample;i++){  // calculate the effective size
	    sum+=cloud[i].Weight * cloud[i].Weight;
      }
      
      W Neff=1/sum;
      if((float)(Neff/(W)NbSample)<Rc)   // if degenerescence  then redistribution 
	    { 
		  Resampling(NbSample);
	    }
      cloud_km1 = cloud;
      return 0;
}


template< typename V, typename W>
vector<V> SISRfilter<V,W>::ExpectedGet()
{
      int N=cloud[0].Value.size();
      vector<V> E(N,0.0);

      for(int i=0;i<N;i++)
	    for(int j=0;j<NbSample;j++)
		  E[i]+=cloud[j].Weight * cloud[j].Value[i];

      return E;
}

template< typename V, typename W>
vector<WeightedSample<V,W> > SISRfilter<V,W>::CloudGet()
{
      return cloud;
}

template< typename V, typename W>
double SISRfilter<V,W>::LikelihoodGet()
{
      return (double)Likelihood;
}

template< typename V, typename W>
void SISRfilter<V,W>::SetRc(const float & rc)
{
      Rc=rc;
}

template<typename V,typename W>
void  SISRfilter<V,W>::SetSeed(const int &s)
{
      Sys->SetSeed(s);  
}

template <typename V, typename W>
void SISRfilter<V,W>::Resampling(int Ns)
{
      int i,j;
      vector<int> index(Ns);
      double *weights=new double[NbSample];
      gsl_ran_discrete_t * g;

      for(i=0;i<NbSample;i++)
	    weights[i]=(double)cloud[i].Weight;

      g=gsl_ran_discrete_preproc(NbSample,weights);

      for (i=0;i<Ns;i++)
	    index[i]=gsl_ran_discrete(r,g);

      sort(index.begin(),index.end());

      NbSample = Ns;

      cloud.resize(Ns);
      for(i=0;i<Ns;i++){
	    cloud[i].Value=cloud[index[i]].Value;
	    cloud[i].Weight=(1./(W)NbSample);
      }

      
      gsl_ran_discrete_free(g);
      
      delete weights;
}

template<typename V,typename W>
int SISRfilter<V,W>::Save(ofstream & file)
{
      if(file){
	    file<<NbSample<<endl;
	    file<<Rc<<endl;
	    Sys->Save(file);
      }return 1;
      return 0;
}

template<typename V,typename W>
int SISRfilter<V,W>::Load(ifstream & file)
{
      if(file){
	    file>>NbSample;
	    file>>Rc;
	    Sys->Load(file);
      }return 1;
      return 0;

}

#ifdef __MPI_USED
template<typename V,typename W>
void   SISRfilter<V,W>::mpi_read_msg(MPI_MESSAGE & msg)
{
      msg>>NbSample;
      msg>>Rc;
      msg>>scheme;
      Sys->mpi_read_msg(msg);  
}

template<typename V,typename W>
void   SISRfilter<V,W>::mpi_write_msg(MPI_MESSAGE & msg)
{
      msg<<NbSample;
      msg<<Rc;
      msg<<scheme;
      Sys->mpi_write_msg(msg);
}
#endif
