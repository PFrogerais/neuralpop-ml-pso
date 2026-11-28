#ifndef hippo_widget_h
#define hippo_widget_h

#include <FL/Fl.H>
#include <FL/Fl_Group.H>
#include "hippocamp_model.h"
#include <FL/Fl_Value_Input.H>
#include <FL/Fl_Button.H>
#include <FL/Fl_Input.H>
#include <FL/Fl_Check_Button.H>
#include <FL/Fl_Choice.H>

class Hippo_Widget : public Fl_Group {
      Hippocamp *hippocamp;
public:
      Hippo_Widget(int X, int Y, int W, int H, const char *L = 0);
      Fl_Value_Input *sigv_2;
      Fl_Value_Input *GPH;
      Fl_Value_Input *To;
      Fl_Value_Input *MOY;
      Fl_Value_Input *SIG;
      Fl_Value_Input *A;
      Fl_Value_Input *B;
      Fl_Value_Input *G;
      Fl_Value_Input *a;
      Fl_Value_Input *b;
      Fl_Value_Input *g;
      Fl_Value_Input *C1;
      Fl_Value_Input *C2;
      Fl_Value_Input *C3;
      Fl_Value_Input *C4;
      Fl_Value_Input *C5;
      Fl_Value_Input *C7;
      Fl_Value_Input *C6;
      Fl_Value_Input *Fech;
      Fl_Value_Input *resolution;
      Fl_Value_Input *seed_h;
  
      Fl_Value_Input *P0;
      Fl_Value_Input *X0;
      Fl_Choice *init;
      Fl_Choice *Input;

      void Draw_Input(vector<dcovector> &DB, const double &T);
      void set_model(void);
      void get_model(void);
      
      Hippocamp * Get_Hippocamp(void);
      void Set_Hippocamp(Hippocamp *);

      int Save(ofstream &file);
      int Load(ifstream &file);
};
#endif
