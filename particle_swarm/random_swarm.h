/** \file random_swarm.h 
 *\brief a swarm with random link
 */
#ifndef RAN_SWARM_H
#define RAN_SWARM_H

#include "swarm.h"
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 

using namespace std;
template<typename THETA, typename F>
/**\brief the RandomSwarm class
 */
class RandomSwarm:public Swarm<THETA,F> {
public:
  int Nl;
  /**\bief construct the RandomSwarm of particles
   */
  RandomSwarm(void);
  /**\brief set the links ramdomly
   */
  void Link(void);

  int Save(ofstream & file);

  int Load(ifstream & file);

  int Load(ifstream & file, ps_function<THETA,F> *func);
};
#include "random_swarm.tpp"
#endif
