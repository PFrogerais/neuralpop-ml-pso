#ifndef SAMPLER_MARKOV_H
#define SAMPLER_MARKOV_H
#include <iostream>
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include "markovian_model.h"
#include "discretpdf.h"
#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif



using namespace std;
/** \brief the sequential importance sampler used for sisr filter (bootstrap,optimal ...)
 */
template< typename V, typename W>
class SI_Sampler{
public:
      Markovian_Model<V,W> *model;
public:

      /**\brief  constructor
       */
      SI_Sampler(void){};
      /**\brief  constructor
       */
      SI_Sampler(Markovian_Model<V,W> *m){model=m;};

      /**\brief draw a set of possible init state
       *\param NbSample number of sample
       */
      virtual  vector<WeightedSample<V,W> > DrawInitCloud(const int & NbSample) =0;
   
      /**\brief draw a set of vector from the importance density Xk given Y0:k X0:k-1
       *\param Y_0tok the observation from 0 to k
       *\param X_0tokm1 the cloud from 0 to km1
       *\return A cloud representing the importance density q(Xk|Y0:k,X0:k-1)
       */
      virtual  vector<WeightedSample<V,W> > Draw(const vector<V> & Y_k, 
						 const vector<WeightedSample<V,W> >  & X_km1) =0;

      /**\brief calculate the weight of cloud for the weighting step in the sisr
       *\param cloud the curent coud at k
       *\param Y_0tok the observation from 0 to k
       *\param X_0tokm1 the cloud from 0 to km1
       *\retrun cloud with its modified weights
       */
      virtual W Weight(vector<WeightedSample<V,W> > & cloud,
		       const vector<V>  &  Y_k,
		       const vector<WeightedSample<V,W> >  & X_km1) =0;
      virtual void SetSeed(const int & s);

      int Save(ofstream & file);

      int Load(ifstream & file);

#ifdef __MPI_USED
      /**\brief write a message for MPI Communication
       *\param msg a MPI message
       */
      virtual void   mpi_write_msg(MPI_MESSAGE & msg);
  
      /**\brief read a message for MPI Communication
       *\param msg a MPI message
       */
      virtual void  mpi_read_msg(MPI_MESSAGE & msg);
#endif

};

template<typename V,typename W>
void SI_Sampler<V,W>::SetSeed(const int & s){
      model->SetSeed(s);
}

template<typename V,typename W>
int SI_Sampler<V,W>::Save(ofstream & file){
      return  model->Save(file);

}

template<typename V,typename W>
int SI_Sampler<V,W>::Load(ifstream & file){
      return model->Load(file);
}



#ifdef __MPI_USED
template<typename V,typename W>
void SI_Sampler<V,W>:: mpi_write_msg(MPI_MESSAGE & msg){
      model-> mpi_write_msg(msg);
}
template<typename V,typename W>
void SI_Sampler<V,W>::mpi_read_msg(MPI_MESSAGE & msg){
      model-> mpi_read_msg(msg);
}
#endif

#endif
