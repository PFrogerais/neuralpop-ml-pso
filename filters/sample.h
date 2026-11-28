/**\file sample.h
 *\brief to compute the sample classe
 */

#ifndef SAMPLE_H
#define SAMPLE_H
#include <vector>
using namespace std;

/**\brief the sample class
 */
template <typename V> 
class Sample {
protected:
  /**\brief Dimension of the Sample
   */
  int Size;

public:
  /**\brief the Sample Value
   */
  vector<V>   Value;

  /**
     \param dimension of the Vector 
  */   
  Sample (int dimension = 0);
   
  /** Get the dimension of the sample
   */
  unsigned int DimensionGet(void);  
};
template<typename V>
Sample<V>::Sample (int dimension)
{
  Size = dimension;
  Value.resize(Size,0);
}

template<typename V>
unsigned int Sample<V>::DimensionGet (void)
{
  return Size;
}
#endif
