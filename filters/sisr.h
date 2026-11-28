///
/// @file   sisr.h
/// @author paul <paul@ibook-g4-de-paul-frogerais.local>
/// @date   Sat Mar  8 10:37:51 2008
/// 
/// @brief  Sequential Imporatance Sampling/Resampling Algorithm
///
/// 
/// 
///

#ifndef SISR_FILTER
#define SISR_FILTER
#include "system.h"
#include "weightedsample.h"
#include "discretpdf.h"
#include "filter.h"
#include <vector>

#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif


template< typename V, typename W> 
class SISRfilter : public Filter<V>
{

      gsl_rng * r;

      W Likelihood;
      
      int seed;

public:
      /** \brief the  particle clouds at km1
       */
      vector<WeightedSample <V, W> >  cloud_km1; 

      /** \brief the curent particle cloud 
       */
      vector<WeightedSample <V, W> > cloud; 

      /**\brief the way to redistribute (REGULARIZED, NORMAL)
       */
      int scheme;
  
      /** \brief Number of particle
       */
      int NbSample;

      /** \brief the resampling criterion
       */
      float Rc;


      /** \brief the system to filtering 
       */
      SI_Sampler<V,W> *Sys;


      SISRfilter(void);               
      ~SISRfilter(void);
      /** \brief set the seed of the random number generator of the discret pdf
	  \param s the seed 
      */
      void  SetSeed(const int &s);

      /** \brief the constructor
       * initialisation of the SISR filter
       *\param Ns number of the cloud
       *\param s a system
       */
      SISRfilter(const int & Ns, SI_Sampler<V,W>* s);               
  

  /// @brief Constructor
  ///
  /// @param Ns number of the cloud
  /// @param s sequential sampler
  /// @param Y the observation at time 0
  ///
  ///
  SISRfilter(const int & Ns, SI_Sampler<V,W>* s, const vector<V> & Y );    
  
      /** \brief the constructor
       * initialisation of the SISR filter
       *\param Ns number of the cloud
       *\param s a system
       *\param Y the observation at time 0
       */

      SISRfilter(const int & Ns, const double &rc, const int &seed, SI_Sampler<V,W>* s);    
      
           
      /** \brief the constructor
       * initialisation of the SISR filter
       *\param Ns number of the cloud
       *\param s a system
       *\param Y the observation at time 0
       *\param X0 the initial state.
       */

      SISRfilter(const int & Ns,
		 SI_Sampler<V,W>* s,
		 const vector<V> & Y,
		 const vector<V> & X0);   

      /** \brief to initialized the first particle cloud of p(X0)
       */
      void Init(void);
      /** \brief update of the SISR filter
       *\param Y the value of the observation
       */
      int FilterUpdate(const vector<V> & Yk);

      /** \brief get the mean of the mutated cloud
       */
      vector<V> ExpectedGet();
      /** \brief The resampling step
       */
      void Resampling(int Ns);


      /** \brief get the cloud
       */
      vector<WeightedSample<V,W> > CloudGet();

      /** \brief get the sum of weight for an iteration
       *\return the value of the sum of wieght
       */
      double LikelihoodGet(void);
      /** \brief set the resampling criterion based on the deviation of the weights
       *\param rc the criterion
       */
      void SetRc(const float & rc);
  
      int Save(ofstream & file);

      int Load(ifstream & file);

#ifdef __MPI_USED
      /** \brief write a message for MPI Communication
       *\param msg a MPI message
       */
      void   mpi_write_msg(MPI_MESSAGE & msg);
      /** \brief read a message 
       *\param msg a MPI message to read
       */
      void   mpi_read_msg(MPI_MESSAGE & msg);
#endif


};


#include "sisr.cpp"
#endif
