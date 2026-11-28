/**\file weightedsample.h
 *\brief compute the weigthed sample class
 */

#ifndef W_SAMPLE_H
#define W_SAMPLE_H

#include "sample.h"

/**\brief this is the WeightedSample class
 * this is a Sample with an associated weight 
 */
template<typename V,typename W>
class WeightedSample : public Sample<V>{
public:
  /**brief the weight of the sample*/
  W Weight;  

  /**\brief the caonstructor
   *\param dimension : the dimension of the sample
   */
  WeightedSample(int dimension);
  WeightedSample(void);
};
template<typename V,typename W>
WeightedSample<V,W>::WeightedSample(int dimension):Sample<V>::Sample(dimension)
{
  Weight=1.0;
}

template<typename V,typename W>
WeightedSample<V,W>::WeightedSample(void)
{
  Weight=1.0;
}

#endif
