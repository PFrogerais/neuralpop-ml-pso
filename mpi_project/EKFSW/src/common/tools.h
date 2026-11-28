#ifndef TOOLS__HH__
#define TOOLS__HH__

#include <iostream>
#include <fstream>
#include <vector>
#include "random_swarm.h"
#include "vn_swarm.h"
#include "likelihood.h"
#include "pso_particle.h"
#include "function.h"

using namespace std;

struct Swarm_Parameters
{
      int            Nadv    ;
      int            Np      ;
      double         Phi     ;
      int            itmax   ;
      double         dev_min ;
      vector<double> Xmin    ;
      vector<double> Xmax    ;
};
void load_signals_name(vector<string> &signals, ifstream &infile);
void save_signals_name(const vector<string> &signal, ofstream &outfile);
void save_swarm_parameters(const  Swarm_Parameters &P, ofstream &outfile);
void load_swarm_parameters(Swarm_Parameters &P, ifstream &infile);
void save_unknown_parameters(Likelihood *l,double *_begin,ofstream &outfile);
void load_unknown_parameters(Likelihood *l,double *_begin,ifstream &infile);
void swarm_loop(const Swarm_Parameters &P, const string &name, ps_function<double,double> *f, const string &labels);
#endif
