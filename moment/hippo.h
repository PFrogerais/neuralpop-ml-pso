#ifndef HIPPO_H
#define HIPPO_H

#include <stdio.h>
#include <iostream>
#include <fstream>
#include <cmath>
#include <gsl/gsl_rng.h> 
#include <gsl/gsl_randist.h> 
#include <vector>


/**\file hippo.h functions relative to the system
 */

#define Netat 11   // Dimension of the state 
#define _1_2pi 0.1591549431

using namespace std;

template<typename V, typename W>
inline W normalDensity(const V & X,
		       const V & m, 
		       const V & sig2);

struct H_Param {

  // synaptic constants :
  double A;
  double B;
  double G;

  // Connectivity constants
  double C1 ;
  double C2 ;
  double C3 ;
  double C4 ;
  double C5 ;
  double C6 ;
  double C7 ;

  // cstes de tps synaptiques
  double g ;
  double a ;
  double b ;

  // param. sigmoide
  double v0 ;
  double e0 ;
  double r  ;

  // param of the high pass filter
  double To  ;
  double GPH ;
  double Sigma_V2;

  //  System noise
  double MOY ;
  double SIG ;

  // smpling frequency
  double  Fech ;

  // discretization frequency
  double Fsim;
};

template<typename V>
class hippocamp_model{
public :

  H_Param P;
  vector<V> X;
  vector<V> Y;
  gsl_rng * r;

  hippocamp_model(void);
  ~hippocamp_model(void);


  vector<V>  systemFunction_srk2(const vector<V> & State,
				 const vector<V> & W);
  
  hippocamp_model(vector<float> Theta);
  
  void simulate(vector<V> & Observation,
		vector<vector<V> > & X, 
		const float & duration);
  void simulate(vector<vector<V> > & Observation,
		vector<vector<V> > & X, 
		const float & duration);
  void simulate(vector<V>  & Observation,
		const int & N);
  V sigmoid(const V & u);
  void  set_seed(const int & s);
};
#include "hippo.cpp"
#endif
