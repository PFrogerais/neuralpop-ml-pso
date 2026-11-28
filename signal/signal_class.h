#ifndef SIGNAL_CLASS_H
#define SIGNAL_CLASS_H


#include <vector>
#include <list>
#include <numeric>
#include <iostream>
#include <fstream>
#include <cmath>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_interp.h>
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include "gnuplot_i.h"


#define SPLINE 0
#define LIN 1




using namespace std;
template <typename T>
class Signal {
  template <typename T2>  friend  Signal<T2> operator+(const Signal<T2> & s1,const Signal<T2> & s2);
  template <typename T2>  friend  Signal<T2> operator-(const Signal<T2> & s1,const Signal<T2> & s2);
  template <typename T2>  friend  ostream & operator<<(ostream &f, const Signal<T2> &s);
protected:

public:
  vector<T> S;
  Signal(void);
  Signal(const vector<T> & s);

  void PushBack(const T & x);
  void Load(char *filename);
  void Save(char *filename);
  void Save(char *filename, float Dt);
  vector<T> GetSignal(void);
  void SetSignal(const vector<T> & s);
  vector<T>  Interpolate(const int & fact,const int & type);
  T Mean(void);
  T Var(void);
  Signal<T> AddNoise(const T & sig2);
  Signal<T>& operator=(const Signal<T>& s);
//   Signal<T>& operator=(const vector<T>& s){
};

template <typename T>
class SignalGP : public Signal<T>
{
  gnuplot_ctrl    *   h;
public:
  SignalGP(void);
  SignalGP(const vector<T> & s);
  void Plot(char *title);
  void Plot(const vector<T> & X,char *title);
};

template <typename T>
class BiDimPlot{
public :
  vector<T> x;
  vector<T> y;
  int size;
  BiDimPlot(const vector<T> &X,
	    const vector<T> &Y,
	  char *s);
  BiDimPlot(void);
 string title;
};

template <typename T>
class GnuPlotView
{
  gnuplot_ctrl    *   h;
  
  vector<BiDimPlot<T> > plots; 

  float xmin;
  float xmax;
  float spanx;
  float moyx;

public :
  GnuPlotView(void);
  void AddPlot(const vector<T> &X,
	       const vector<T> &Y,
	       char *s);

  void AddPlot(const T &DX,
	       const vector<T> &Y,
	       char *s);

  void AddPlot(const vector<T> &X,
	       const vector<vector<T> >&Y,
	       char *s);

  void AddPlot(const T &DX,
	       const  vector<vector<T> > &Y,
	       char *s);

  void RmPlot(const char *s);
  void Replot(void);
  void Clear(void);  
  void Update(void);
  void ZoomX(float alpha);  
  void MoveX(float x);
  int Cut(BiDimPlot<T> &p,const char *s);
};



#include "signal_class.tpp"
#endif
