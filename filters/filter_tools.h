#ifndef TOOLS__INCLUDE__FILE
#define TOOLS__INCLUDE__FILE

#include "cpplapack.h"
#include <vector>
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#define _2_PI_ 6.283185307

#ifdef __MPI_USED
#include "mpi_communicator.h"
#endif

using namespace std;
using namespace CPPL;

/// Compute the exponential of a matrix
///
/// @param A the matrix
///
/// @return the exponential of A
///
dgematrix expm(const dgematrix &A);
double norm_1(const dgematrix &A);
dcovector getPadeCoefficients(const int & m);
dgematrix PadeApproximantOfDegree(const dgematrix A, const int &m);
dgematrix expm_old(const dgematrix &A);

/** \brief compute the cholesky decompisition
 * \param A the symetric and semi difinite positive matrix
 * \param L the lower matrix
 * \return 1 if A is not semi difinite positive.
 */
int  cholesky(const dsymatrix & A, dgematrix & L);

/** \brief compute the cholesky decompisition
 * \param A the symetric and semi difinite positive matrix
 * \param L the lower matrix
 * \return 1 if A is not semi difinite positive.
 */
int  cholesky(const dgematrix & A, dgematrix & L);

/** \brief draw from a multivariate gaussian distribution
 * \param X the random result 
 * \param r a pointer to a GSL random number generator
 * \param Q the covariance matrix
 * \return 1 if Q is not semi positive definite
 */
int multivariate_normal_draw(dcovector & X,gsl_rng * r,const dsymatrix & Q);

/** \brief draw from a multivariate gaussian distribution
 * \param X the random result 
 * \param r a pointer to a GSL random number generator
 * \param Q the covariance matrix
 * \return 1 if Q is not semi positive definite
 */
int multivariate_normal_draw(dcovector & X,gsl_rng * r,const dgematrix & Q);

/** \brief return the value of the multinomial gaussian probability density
 * \param X the centered variable
 * \param Q the covariance matrix
 */
long double multivariate_normal_evaluate(const dcovector & X,const  dsymatrix &Q);
/** \brief return the det of a symetric and semi definite posive matrix
 * \param A the matrix
 * \return the det
 */
long double multivariate_normal_evaluate(const dcovector & X,const  dgematrix &Q);
/** \brief return the det of a symetric and semi definite posive matrix
 * \param A the matrix
 * \return the det
 */
double det(const dsymatrix & A);
/** \brief return the det of a symetric and semi definite posive matrix
 * \param A the matrix
 * \return the det
 */
double det(const dgematrix & A);
/** \brief convert a lapack vector into a std vector 
 * \param Z the lapack vector
 * \return the std vector
 */
vector<double> lapack_to_std(const dcovector &Z);
/** \brief convert a std vector into a lapack vector 
 * \param X the std vector
 * \return the lapack vector
 */
dcovector std_to_lapack(const vector<double> &X);
/** \brief convert a lapack matrix into a std vector of std vector 
 * \param X the lapack matrix
 * \return the std vector of std vector
 */
vector<vector<double> > lapack_to_std(const dgematrix & M);
/** \brief convert a std vector of std vector into a lapack matrix
 * \param X the std vecor
 * \return the lapack matrix
 */
dgematrix std_to_lapack(const vector<vector<double> > &M);


int save_dcovector(const  dcovector &X, ostream &s);
int save_dgematrix(const  dgematrix &M, ostream &s);
int save_dsymatrix(const  dsymatrix &M, ostream &s);

int load_dcovector(dcovector &X, istream &s);
int load_dgematrix(dgematrix &M, istream &s);
int load_dsymatrix(dsymatrix &M, istream &s);


vector<double> mean_std_vector(const vector<vector<double > > &X);
dsymatrix cov(const vector<vector<double> > &X);
dsymatrix cov(const dgematrix &X);
dcovector mean(const dgematrix &X);
dcovector mean(const vector<vector<double> > &X);

int save_signal(const vector<vector<double> > &Y, const char *filname, const char *comments="#");
int load_signal(vector<vector<double> > &Y, const char *filname);

void shake(gsl_rng *r, vector<vector< double> > &X);

template<typename T>
ostream &operator<<(ostream &s, const vector<T> &v){
      int i,N=v.size();
      for(i=0;i<N;i++)
	    s<<v[i]<<" ";
      return s;
}

#ifdef __MPI_USED

MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const dcovector &v);

void operator >>(MPI_MESSAGE& mpi_message, dcovector &object);


MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const dgematrix &M);

void operator >>(MPI_MESSAGE& mpi_message, dgematrix &M);

MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const dsymatrix& M);

void operator >>(MPI_MESSAGE& mpi_message, dsymatrix &M);


#endif


#endif
