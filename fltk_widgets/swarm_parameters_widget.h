#ifndef swarm_parameters_widget_h
#define swarm_parameters_widget_h

#include <FL/Fl.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Check_Browser.H>
#include <FL/Fl_Value_Input.H>
#include "tools.h"

class Swarm_Parameters_Widget : public Fl_Group 
{
      Swarm_Parameters Parameters; 
public:
      Fl_Value_Input   *Min          ;
      Fl_Value_Input   *Max          ;
      Fl_Value_Input   *Deviation    ;
      Fl_Value_Input   *Phi          ;
      Fl_Value_Input   *itmax        ;
      Fl_Value_Input   *Advisors     ;
      Fl_Value_Input   *Particles    ;
      Fl_Check_Browser *Param_Browser;

      vector<double> min;
      vector<double> max;

      Swarm_Parameters_Widget(int X, int Y, int W, int H, const char *L = 0);

      void Add(const char * name, const double &xmin, const double &xmax);

      Swarm_Parameters Get_Swarm_Parameters(void);
      void Set_Swarm_Parameters(const Swarm_Parameters &P,const vector<int> &V );
      vector<int> Get_Selected(void);
      string Unknown_Param_Get(void);

      void         cb__i(Fl_Check_Browser*, void*);
      static void    cb_(Fl_Check_Browser*, void*);
      void      cb_Min_i(Fl_Value_Input*, void*);
      static void cb_Min(Fl_Value_Input*, void*);
      void      cb_Max_i(Fl_Value_Input*, void*);
      static void cb_Max(Fl_Value_Input*, void*);
      
};
#endif
