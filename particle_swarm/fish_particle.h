#ifndef FISH_PARTICLE_H
#define FISH_PARTICLE_H
#define GOOD 1
#define NEUTRAL 0
#define EXCELLENT 2
#define NEW 3
#define CONFINED 4
#include "particle.h"

/**\ fish_Particle.h
 *\ a Particle which learn with its recent past
 */

using namespace std;

/**\brief the Fish_Particle class
 */
template <typename THETA, typename F>

class Fish_Particle : public Particle<THETA,F>
{
public :
  int quality;
  vector<Particle<THETA,F> *> Advised;
  double phi;
  double delta;
  int it;
  int fitness;
public :
  Fish_Particle(void);
  Fish_Particle(const int &N);

  void AddAnAdvisor(Fish_Particle<THETA,F> *AnAdvisor);
  /**\brief comparison by pseudo gradient 
   */
  void InformationUpdate(void);
  void PositionUpdate(void);

  int Load(ifstream &f);
  int Save(ofstream &f);
private :
  void pivot_update(void);
  void noisy_pivot_update(void);
  void gaussian_update(void);
  void new_update(void);
  void blind_update(void);
};
template<typename THETA>
void ran_sphere(vector<THETA> &X, const THETA R,gsl_rng * r);
template<typename THETA>
void ran_gaussian_isotrope(vector<THETA> &X, const THETA R,gsl_rng * r);
template<typename THETA,typename F>
void pivot_weight(const F & BestScore,const F & BestInformedScore,THETA &c2, THETA &c3);
#include "fish_particle.tpp"
#endif
