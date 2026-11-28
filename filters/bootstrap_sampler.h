#ifndef BOOTTRAP_SAMPLER
#define BOOTTRAP_SAMPLER
#include "system.h"

template<typename V,typename W>
/**\brief This sampler use the transition probability density.
 */
class Bootstrap_Sampler:public SI_Sampler<V,W>
{
public :
      Bootstrap_Sampler(void){};

      Bootstrap_Sampler(Markovian_Model<V,W> *m){this->model=m;};

      /** \brief draw a set of possible init state
       *\param NbSample number of sample
       */
      vector<WeightedSample<V,W> > DrawInitCloud(const int & NbSample);
   
      /** \brief draw a vector Xk given Xkm1
       *\param Yk the observation at k
       *\param Xkm1 the state at k-1
       *\return Xk
       */
      vector<WeightedSample<V,W> > Draw(const vector<V>  & Y_k, 
					const vector<WeightedSample<V,W> > & X_km1);

      /** \brief calculate the weight for the weighting step in the sisr
       *\param Yk the observation at time k
       *\param Xk the state at time k
       *\param Xkm1 the state at time k-1
       * \return the weight
       */
      W Weight(vector<WeightedSample<V,W> > & cloud,
	       const vector<V>  &  Y_k,
	       const vector<WeightedSample<V,W> >  & X_k);

};
template<typename V,typename W>
vector<WeightedSample<V,W> > Bootstrap_Sampler<V,W>::DrawInitCloud(const int & NbSample){
      vector<WeightedSample<V,W> > cloud(NbSample);
      int i;
      for(i=0;i<NbSample;i++){
	    cloud[i].Value=this->model->DrawInit();
	    cloud[i].Weight=1./(W)NbSample;
      }
      return cloud;
}
template<typename V,typename W>
vector<WeightedSample<V,W> > Bootstrap_Sampler<V,W>::Draw(const vector<V> &  Yk,
							  const vector<WeightedSample<V,W> > & X_km1){
      int i;
      int N = X_km1.size();
      vector<WeightedSample<V,W> > cloud=X_km1;
      
      for(i=0;i<N;i++)
	    cloud[i].Value=this->model->DrawTransition(X_km1[i].Value);

      return cloud;
}
template<typename V,typename W>
W Bootstrap_Sampler<V,W>::Weight(vector<WeightedSample<V,W> > & cloud,
				 const vector<V>  &  Yk,
				 const vector<WeightedSample<V,W> > & X_km1){
      int N=cloud.size();
      int i;
      W sum=0.;

      for(i=0;i<N;i++){
	    cloud[i].Weight *=  this->model->ObservationDensity(Yk, cloud[i].Value);
	    sum+=cloud[i].Weight;
      }
      return sum;
}
#endif


