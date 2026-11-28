#ifndef PSO_PART_H
#define PSO_PART_H

#include "particle.h"
using namespace std;

template <typename THETA,typename F>
class PSO_Particle: virtual public Particle<THETA,F> 
{
public :
  /** \brief the constriction parameter
   */
  float phi;

  PSO_Particle(void);
  PSO_Particle(ps_function<THETA,F> *f);
  PSO_Particle(const int & N);
  PSO_Particle(const vector<THETA> & xmin,
	       const vector<THETA> & xmax,
	       ps_function<THETA,F> *func);
  ~PSO_Particle(void);

  void PositionUpdate(void);
  int Load(ifstream &f);
  int Save(ofstream &f);

};

#include "pso_particle.tpp"
#endif 
