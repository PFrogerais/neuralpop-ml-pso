#ifndef OPTIMAL_SAMPLER
#define OPTIMAL_SAMPLER

#include "system.h"

template<typename V,typename W>
/** \brief This sampler use the optimal importance density.
 */
class Optimal_Sampler:public SI_Sampler<V,W>
{
      /** \brief A markovian model which p(xk|xk-1,yk) is simulable
       */
      Markovian_Opt_Model<V,W> *model;
public :

      Optimal_Sampler(void){};

      Optimal_Sampler(Markovian_Opt_Model<V,W> *m):SI_Sampler<V,W>::SI_Sampler(m){model=m;};

      vector<WeightedSample<V,W> > DrawInitCloud(const int & NbSample);

      vector<WeightedSample<V,W> > Draw(const vector<V> & Y_k, 
					const vector<WeightedSample<V,W> >  & X_km1);

      W Weight(vector<WeightedSample<V,W> > & cloud,
	       const vector<V> &Y_k,
	       const vector<WeightedSample<V,W> >  & X_km1);

      void SetSeed(const int & s);
};


template<typename V,typename W>
vector<WeightedSample<V,W> > Optimal_Sampler<V,W>::DrawInitCloud(const int & NbSample){
      vector<WeightedSample<V,W> > cloud(NbSample);
      int i,j;
      for(i=0;i<NbSample;i++){
	    cloud[i].Value=model->DrawInit();
	    cloud[i].Weight=1./(W)NbSample;	    
      }
      return cloud;
}


template<typename V,typename W>
vector<WeightedSample<V,W> > Optimal_Sampler<V,W>::Draw(const vector<V>  & Yk,
							const vector<WeightedSample<V,W> >  & X_km1)
{
      int i, j, N=X_km1.size();
      vector<WeightedSample<V,W> > cloud=X_km1;
      
      for(i=0;i<N;i++){
	    cloud[i].Value=model->DrawOptimal(Yk,X_km1[i].Value);
      }
      return cloud;
}


template<typename V,typename W>
W Optimal_Sampler<V,W>::Weight(vector<WeightedSample<V,W> > & cloud,
			       const vector<V>  &  Yk,
			       const vector<WeightedSample<V,W> >  & X_km1)
      
{
      int i, N=cloud.size();
      W sum=0.;

      for(i=0;i<N;i++)
	    {
		  cloud[i].Weight *= model->ObsOptimalDensity(Yk,X_km1[i].Value);
		  sum+=cloud[i].Weight;
	    }
      return sum;
}


template<typename V,typename W>
void Optimal_Sampler<V,W>::SetSeed(const int & s)
{
      model->SetSeed(s);
}

#endif
