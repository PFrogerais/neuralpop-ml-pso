#ifndef DISCRET_PDF
#define DISCRET_PDF

#include <vector>
#include <stdlib.h>
#include <time.h>
#include <algorithm>

#include "weightedsample.h"
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include "filter_tools.h"
/**\file discretpdf.h
 *\brief discribe a class of discret probability density function
 */

#define NORMAL 1
#define SYSTEMATIC 2
#define REGULARIZED 3
#define GAUSSIAN 4

using namespace std;

/**\brief the discret PDF class
 */
template<typename V,typename W>
class DiscretPDF 
{
protected:

      gsl_rng * r;

      /** \brief the set of the weihted sample
       */
      vector<WeightedSample<V,W> > cloud;


public:
      /** \brief the dimension of the discret PDF
       */
      int Size;

      /**\brief the constructor
       */
      DiscretPDF(void);
      ~DiscretPDF(void);
      /**\brief set the seed of the random number generator
	 \param s the seed 
      */
      void  SetSeed(const int &s);

      /**\brief the constructor
       *\param C the set of weithed samples
       */
      DiscretPDF(const vector<WeightedSample<V,W> > & C);

      /*   ~DiscretPDF(void); */
      /** \brief draw sample from the discret probability
       *\param Nsample : number of sample to draw
       *\param Scheme : The resampling Sheme, NORMAL,REGULARIZED
       */
      vector<WeightedSample<V,W> > Draw(const int & Nsample,
					const int & Scheme);

      /** \brief set new weighted sample
       *\param C : the new Weighted Sample
       */
      void WeightedSampleSet(const vector<WeightedSample<V,W> > & C);
};
#include "discretpdf.cpp"
#endif
