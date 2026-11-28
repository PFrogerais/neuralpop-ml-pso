#ifndef __FILTER__H
#define  __FILTER__H

#include <vector.h>

template<typename V>
class Filter 
{
public :
  virtual void FilterUpdate(void)=0;
  virtual vector<V> ExpectedGet(void)=0;
};

#endif
