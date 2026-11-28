#ifndef TOOLS_H__INCLUDED
#define TOOLS_H__INCLUDED

#include "array.h"
#include "float.h"

#include <gsl/gsl_rng.h>

ARRAY<double> BSpline_Linear(const ARRAY< ARRAY<double> > &D, const double &x, const unsigned int& n);
ARRAY<double> BSpline_Circular(const ARRAY< ARRAY<double> > &D, const double &x, const unsigned int& n);

double Get_Triangle_Surface(const ARRAY<double>& p1, const ARRAY<double>& p2, const ARRAY<double>& p3);
double Get_Connexe_Area_Surface(const ARRAY< ARRAY<double> >& pts);
double Get_Connexe_Sliced_Polyedre_Volume(const ARRAY< ARRAY< ARRAY<double> > >& pts);
double Get_Triedre_Volume(const ARRAY<double>& p1, const ARRAY<double>& p2, const ARRAY<double>& p3, const ARRAY<double>& p4);
bool Is_Triedre_Inside(const ARRAY<double>& p1, const ARRAY<double>& p2, const ARRAY<double>& p3, const ARRAY<double>& p4, const ARRAY<double>& p);
double Get_8_Polyedre_Volume(const ARRAY< ARRAY< ARRAY<double> > >& pts);
bool Is_8_Polyedre_Inside(const ARRAY< ARRAY< ARRAY<double> > >& pts, const ARRAY<double>& p);

void Start_Simulation(const int& seed = -1);
void End_Simulation(void);
double Uniform_Simulation(void);

void Fusion_Stat(const ARRAY<uint>& n, const ARRAY<double>& m, const ARRAY<double>& v, uint &N, double &M, double &V);

double MC_8_Polyedre_Integration(double (*func)(const ARRAY<double>&), const ARRAY< ARRAY< ARRAY<double> > >& shape, const double& error = 5e-2, const uint &iter = 100);

#endif
