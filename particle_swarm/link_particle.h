#ifndef LINK_PART_H
#define LINK_PART_H

#include "particle.h"
using namespace std;

template <typename THETA,typename F>
class Link_Particle: virtual public Particle<THETA,F> 
{

  float alpha;
  float sigma;
public :

  Link_Particle(void);
  Link_Particle(const int & N);
  ~Link_Particle(void);

  /** \brief update the new positions
   */
  void PositionUpdate(void);
  /** \brief set the value of phi
   */
  void SetAlpha(const float & );
  void SetSigma(const float & s);
  
  void Load(ifstream &f);
  void Write(ofstream &f);
};
template <typename THETA>
vector<THETA> normalize(vector<THETA> V);
template <typename THETA>
THETA norm(vector<THETA> V);

#include "link_particle.tpp"
#endif 
