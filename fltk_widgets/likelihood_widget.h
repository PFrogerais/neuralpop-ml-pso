#ifndef likelihood_widget_h
#define likelihood_widget_h

#include <FL/Fl.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Check_Browser.H>
#include <FL/Fl_Value_Input.H>
#include "likelihood.h"
#include "filter.h"
class Likelihood_Widget : public Fl_Group
{

public:
      Fl_Check_Browser *Param;
      Fl_Value_Input *Min;
      Fl_Value_Input *Max;
      Fl_Value_Input *N;
      vector<double *> Theta;
      Likelihood_Widget(int X, int Y, int W, int H, const char *L = 0);
      void Loop(vector<double> &X,  vector<double> &v, vector<vector<double> > *Y, Filter<double> *f);
};

#endif
