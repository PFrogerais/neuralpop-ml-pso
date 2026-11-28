#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <gsl/gsl_sort_double.h>
using namespace std;
void sort_swarm(const char *filename,vector<vector<double> > &X);
int load_swa_file(const char *filename, vector<string> & labels, int & it);
