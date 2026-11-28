#ifndef __FILTER__H
#define  __FILTER__H

#include <vector>

template<typename V>
class Filter 
{
protected :
      vector<V> Xp;
public :
      Markovian_Model<V,long double> *model;
      vector<V> PredictionGet(void);
      Filter(void){};
      Filter(Markovian_Model<V,long double> *m);
      virtual int FilterUpdate(const vector<V> & Y)=0;
      virtual vector<V> ExpectedGet(void)=0;
      virtual void Init(void)=0; 
      virtual double LikelihoodGet(void)=0;
      virtual void SetSeed(const int & s)=0;
      virtual int Save(ofstream &file);
      virtual int Load(ifstream &file);

#ifdef __MPI_USED
      /**\brief write a message for MPI Communication
       *\param msg a MPI message
       */
      virtual void   mpi_write_msg(MPI_MESSAGE & msg);
      /**\brief read a message 
       *\param msg a MPI message to read
       */
      virtual void   mpi_read_msg(MPI_MESSAGE & msg);
#endif

};
template<typename V>
Filter<V>::Filter(Markovian_Model<V,long double> *m)
{
      model=m;
}

template<typename V>
vector<V> Filter<V>::PredictionGet(void)
{
      return Filter<V>::Xp;
}
template<typename V>
int Filter<V>::Save(ofstream &file){
      model->Save(file);
      return 0;
}
template<typename V>
int Filter<V>::Load(ifstream &file){
      model->Load(file);
      return 0;
}
#ifdef __MPI_USED

template<typename V>
void   Filter<V>::mpi_write_msg(MPI_MESSAGE & msg)
{
      model->mpi_write_msg(msg);
}
template<typename V>
void   Filter<V>::mpi_read_msg(MPI_MESSAGE & msg)
{
      model->mpi_read_msg(msg);
}
#endif

#endif
