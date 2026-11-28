/** \file Swarm.h 
 *\brief describe the Swarm class, the Particles set
 */
#ifndef SWARM_H
#define SWARM_H

#include <vector>
#include <math.h>
#include <iostream>
#include <fstream>
#include "function.h"
#include "particle.h"

using namespace std;
template<typename THETA, typename F>
/** \brief the Swarm class
 */
class Swarm {

  template <typename T1, typename T2>
  friend ostream & operator<<(ostream &f, const Swarm<T1,T2> &s);

public:
  /** \brief the number of Particles in the swarm
   */
  int Size;
  
  int Nb_Eval;
  /** \brief the swarm of the Particle
   */
  vector<Particle<THETA,F> *> Sw;

  /** \brief construct the swarm of Particles
   */
  Swarm(void);

  /** \brief add a Particle to the swarm
   *  \param a Particle
   */
  void  AddParticle(Particle<THETA,F> * P);
  void  ClearParticle(void);
  /** \brief set the links ramdomly
   */
  virtual  void Link(void)=0;

  /** \brief initialisation of the limits
   * \param xmin the min of the space
   * \param xmax the max of the space
   */
  void  Init(const vector<THETA> & xmin,
	     const vector<THETA> & xmax,
	     ps_function<THETA,F> *func);

  /** \brief update all the Particles
   */
  void Update(void);

  /** \brief return the best Particle of the Particle set
   */

  Particle<THETA,F> * GetBestParticle(void);

  /** \brief return the deviation of the score of the particles
   */
  double GetDeviation(void);

  /** \brief return the center of the swarm
    * \return the center
  **/
  vector<THETA>  barycentre(void);

  /** \brief return the ray of the sphere include the particles
    * \return the ray
  **/
  double GetRay(void);
  /** \brief save the swarm positions in filename 
    * \param filename the name of the file
  */
  void Save(const char* filename);

  /** \brief load the swarm positions from filename 
    * \param filename the name of the file
    * \param func the function to maximize
  */
  int Load(ifstream & filename, ps_function<THETA,F> *func);
  
  /** \brief save the swarm parameters in a file stream 
    * \param file the name of the stream
  */
  int Save(ofstream & file);
  /** \brief load the swarm parameters from a file stream 
    * \param file the name of the stream
  */
  int Load(ifstream & file);

};
template <typename THETA>
THETA vector_distance(vector<THETA> X1,vector<THETA> X2);
#include "swarm.tpp"
#endif
