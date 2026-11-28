#ifndef RING__SWARM
#define RING__SWARM

#include "swarm.h"

template<typename THETA, typename F>
class Ring_Swarm: public Swarm<THETA,F>
{
public :
  int Nl;
  Ring_Swarm(void);
  void  Link(void);
};
#include "ring_swarm.tpp"
#endif
