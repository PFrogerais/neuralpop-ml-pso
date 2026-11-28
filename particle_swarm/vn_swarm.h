/** \file vn_swarm.h 
 *\brief a swarm with von neumann link
 */
#ifndef VN_SWARM_H
#define VN_SWARM_H

#include "swarm.h"

using namespace std;
template<typename THETA, typename F>
/** \brief the Von Neumann Swarm class
 */
class VN_Swarm:public Swarm<THETA,F> {
public:
  VN_Swarm(void);
  /** \brief set the links ramdomly
   */
  void Link(void);
};
#include "vn_swarm.tpp"
#endif
