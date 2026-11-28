/**\file particle.h
 *\brief describe the particle used in particle swarm Optimisation
 */

#ifndef PARTICLE
#define PARTICLE

#include <vector>
#include <math.h>
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include <fstream>
#include <iostream>
#include "function.h"

#ifdef __MPI_USED
#include "mpi_tools.h"
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif

using namespace std;
/** \brief the Particle class
 */
template <typename THETA,typename F>
class Particle
{
  template <typename T1, typename T2>  friend  ostream & operator<<(ostream &f, const Particle<T1,T2> &p);
protected :  
  gsl_rng * r; 
 public :
    /** \brief the best position of the Particle
   */
  vector<THETA> BestPosition;
  /** \brief the best score of the Particle
   */
  F BestScore;

  /** \brief the speed of the Particle
   */
  vector<THETA> Speed;
  /** \brief the position of the Particle
   */
  vector<THETA> Position;
  /** \brief the score of the Particle
   */
  F Score;
  /** \brief the best position of the Particle
   */
  vector<THETA> BestInformedPosition;
  /** \brief the best score of the Particle
   */
  F BestInformedScore;
  /** \brief the set of Advisor Particle
   */
  vector<Particle<THETA,F> *> Advisors;
  /** \brief the ps_function to maximize
   */
  ps_function<THETA,F> *f;
  /** \brief the min value of the space
   */
  vector<THETA> Xmin;
  /** \brief the max value of the space
   */
  vector<THETA> Xmax;
  /** \brief the dimension of the space
   */
  int Dimension;
  /** \brief the constructor
   */
  Particle(void);
  Particle(ps_function<THETA,F> *f);
  Particle(const vector<THETA> & xmin,const vector<THETA> & xmax, ps_function<THETA,F> *func);
  virtual ~Particle(void);
  /** \brief the constructor
   *\param N size of the position and of the speed
   */
  Particle(const int & N);
  /** \brief  return the best position of the Particle
   */
  vector<THETA> GetBestPosition(void);
  vector<THETA> GetPosition(void);

  /** \brief return the best score visited by the Particle
   */
  F GetBestScore(void);

  /** \brief to set the new dimension of the particule space
   * \param dim : the new dimension
   */
  void SetDimension(const int& dim);

  int GetDimension(void);

  /* \brief to add an new advisor to the Particle
   * \param AnAdvisor : the reference of the new advisor
   */
  void AddAnAdvisor(Particle<THETA,F> *AnAdvisor);

  /** \brief to clear the set of the Advisors
   */
  void ClearAdvisor(void);

  /** \brief random initialisation of the initial position and speed
   * \param Xmin the min of the position
   * \param Xmax the max of the position
   * \param *func the ps_function to maximize
   */
  void Init(const vector<THETA> & xmin,
	    const vector<THETA> & xmax,
	    ps_function<THETA,F> *func);
  /** \brief random initialisation of the initial position and speed
   */
  void Init(void);
  
  /** \brief determined initialisation of the initial position and speed
   *\param InitPosition the initial postion
   * \param Xmin the min of the position
   * \param Xmax the max of the position
   * \param *func the ps_function to maximize
   */
  void Init(const vector<THETA> & InitPosition,
	    const vector<THETA> & xmin, 
	    const vector<THETA> & xmax, 
	    ps_function<THETA,F> *func);
  /** \brief update the information
   */
  void InformationUpdate(void);

  void Set_Seed(const int &seed);
  /** \brief update the new positions
   */
  virtual  void PositionUpdate(void) =0;

  virtual  int Load(ifstream &f)=0;
  virtual  int Save(ofstream &f)=0;

#ifdef __MPI_USED
  void mpi_evaluation(void);
#endif

};
#include "particle.cpp"
#endif


