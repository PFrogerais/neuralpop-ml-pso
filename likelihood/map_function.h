#include "likelihood.h"


class MCMAP_Function : public MC_likelihood
{
  vector<double> Mean;
  vector<double> Sigma;

public:
  MCMAP_Function(void){};
  /** \brief A constructor
   *\param Obs the Observation from 0 to N
   *\param N the number of particle used for the SISR filter
   *\param s the sampler
   */
  MCMAP_Function(const vector<vector<double> > & Obs,
		const int & N,
		SI_Sampler<double,long double> *s);
  /** \brief A constructor
   *\param s the sampler
   */
  MCMAP_Function(SI_Sampler<double,long double> *s);
  /** \brief A constructor
   *\param Obs the Observation from 0 to N which Yk is scalar
   *\param N the number of particle used for the SISR filter
   *\param s the sampler
   */
  MCMAP_Function(const vector<double> & Obs, 
		const int & N, 
		SI_Sampler<double,long double> *s);

  double evaluate(const vector<double> & Theta);

  int Save(ofstream & file);

  int Load(ifstream & file);
  /** \brief Set gaussian (uncorrelated) a priori.
    * \param M the mean vector
    * \param S the deviation vector
    */
  int  Set_Gaussian(const vector<double> & M, const vector<double> & S);
  /** \brief Get gaussian (uncorrelated) a priori.
    * \param M the mean vector
    * \param S the deviation vector
    */
  int  Get_Gaussian( vector<double> & M,  vector<double> & S);

#ifdef __MPI_USED
  /** \brief write a message for MPI Communication
   *\param msg a MPI message
   */
  void   mpi_write_msg(MPI_MESSAGE & msg);
  /** \brief read a message 
   *\param msg a MPI message to read
   */
  void   mpi_read_msg(MPI_MESSAGE & msg);
#endif
  

};
