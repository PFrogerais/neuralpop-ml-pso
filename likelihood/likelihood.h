#ifndef LIKELIHOOD_H
#define LIKELIHOOD_H

/** \file likelihood.h
 *\brief A set of class to compute the likelihood of Markovian systems
 */

#include "function.h"
#include "system.h"
#include "sisr.h"
#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#define EVALUATE 1001
#define INIT_FUNCTION 1002
#endif

class Likelihood :public ps_function<double,double>
{
      double   *_theta_first;
public :
      vector<vector<double> > *Y;
      Filter<double> *F;
      vector<double*> Theta;

      Likelihood(void);

      Likelihood(vector<vector<double> > *y, Filter<double> *f);

      /** \brief The constructor (needed For MPI).
	  \param *y a pointer for data
	  \param *f a ponter for the filter
	  \param *_first the adress of the first parameter in a struct of parameters
      */
      Likelihood(vector<vector<double> > *y, Filter<double> *f, double   *_first);

      /** \brief Compute the likelihood for Theta
       *  \param Theta value in the Position Space
       *  \return the value of L(Theta)
       */
      double evaluate(const vector<double> & Theta);
      /** \brief save parameters (not data Y) in the file stream
       *\param file the stream 
       */

      int Save(ofstream & file);
      /** \brief load parameters from the file stream
       *\param file the stream 
       */
      int Load(ifstream & file);

      /** \brief set a value to the unknown parameters
       *\param T the value of the parameter
       */
      virtual void SetTheta(const vector<double> & T);
      /** \brief add a unknown parameter 
       *\param p the adress of the unknown parameter to add
       */
      void UParamAdd(double *p);
      /** \brief delete a unknown parameter 
       *\param p the adress of the unknown parameter to delete
       */
      void UParamDel(double *p);
      /** \brief clear the vector of unknown parameters
       */
      void UParamClear(void);
      /** \brief add a parameter to track
       *\param p the adress of the tracked parameter to add
       *\param sig the gaussian diffusion for tracking
       */
#ifdef __MPI_USED
      /**\brief write a message for MPI Communication
       *\param msg a MPI message
       */
      void   mpi_write_msg(MPI_MESSAGE & msg);
      /**\brief read a message 
       *\param msg a MPI message to read
       */
      void   mpi_read_msg(MPI_MESSAGE & msg);
#endif

};


#endif


