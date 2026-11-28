#ifndef lo_parameters_widget_h
#define lo_parameters_widget_h

#include <FL/Fl.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Check_Browser.H>
#include <FL/Fl_Value_Input.H>
#include "tools.h"
class LO_Parameters_Widget : public Fl_Group 
{

public:

      vector<double> X0;

      Fl_Value_Input *Xinit;

      Fl_Check_Browser *Param_Browser;

      LO_Parameters_Widget(int X, int Y, int W, int H, const char *L = 0);

      void Add(const char * name, const double &x);

      void Set_LO_Parameters(const vector<double> &x0,const vector<int> &V );

      vector<int> Get_Selected(void);

      vector<double> Get_Init(void);

      string Unknown_Param_Get(void);

      void         cb__i(Fl_Check_Browser*, void*);
      static void    cb_(Fl_Check_Browser*, void*);

      void      cb_Xinit_i(Fl_Value_Input*, void*);
      static void cb_Xinit(Fl_Value_Input*, void*);
};
#endif
