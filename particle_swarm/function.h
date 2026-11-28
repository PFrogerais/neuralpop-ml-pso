/**\file ps_function.h
 *\brief describe the ps_function to maximize
 */
#ifndef PS_FUNCTION_H
#define PS_FUNCTION_H

#include <vector>
#include <math.h>
#include<iostream>
#ifdef __MPI_USED
#include "mpi_communicator.h"
#include "vector_mpi.h"
#endif


using namespace std;

/**\brief the ps_function class
 */
template<typename PART,typename F>
class ps_function
{
 public:
  int Dim;
  PART Dx;
  /**\brief the constructor
   */
  ps_function(void){Dim=0; Dx=1e-3;};

  /**\brief return the value of f(Position)
   *\param Position a value in the Position Space
   */
  virtual F evaluate(const vector<PART> & Position) =0;

  vector<F> df_evaluate(const vector<PART> & Position);

#ifdef __MPI_USED
  /**\brief write a message for MPI Communication
   *\param msg a MPI message
   */
  virtual void   mpi_write_msg(MPI_MESSAGE & msg) =0;
  /**\brief read a message 
   *\param msg a MPI message to read
   */
  virtual  void   mpi_read_msg(MPI_MESSAGE & msg) =0;
#endif
};

template <typename PART, typename F>
vector<F> ps_function<PART,F>::df_evaluate(const vector<PART> & x){
  int i=0;
  int N=x.size();
  vector<PART> df(N),y=x;
  for (i=0;i<N;i++){
    y[i]=x[i]+Dx;
    df[i] = (evaluate(y)-evaluate(x)) / Dx;
    y[i]=x[i];
  }
  return df;
}
#endif

