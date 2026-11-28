/** \file vn_swarm.h 
 *\brief a swarm with von neumann link
 */
#ifndef LB_SWARM_H
#define LB_SWARM_H

#include "swarm.h"

using namespace std;
template<typename THETA, typename F>
/**\brief the Von Neumann Swarm class
 */
class Lbest_Swarm:public Swarm<THETA,F> {
public:
  Lbest_Swarm(void);
  /**\brief set the links ramdomly
   */
  void Link(void);
  
  //  int Save(ofstream & file);
  
  //  int Load(ifstream & file);
  
  //  int Load(ifstream & file, ps_function<THETA,F> *func);
};
#include "lbest_swarm.tpp"
#endif
