#ifndef EKF_ML_SW_h
#define EKF_ML_SW_h

#include <FL/Fl.H>
#include <FL/Fl_Double_Window.H>
#include <FL/Fl_Tabs.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Button.H>
#include <FL/Fl_Input.H>
#include <FL/Fl_Value_Input.H>
#include <FL/Fl_Pixmap.H>
#include <FL/Fl_File_Chooser.H>



#include "hippo_widget.h"
#include "import_data_widget.h"
#include "signal_widget.h"
#include "select_signal_widget.h"
#include "swarm_parameters_widget.h"
#include "swarm_widget.h"
#include "extended_kalman_filter.h"
#include "image.h"
#include "tools.h"

static Fl_Pixmap image_model(idata_model);
class EKF_ML_SW_UI {
public:
      EKF_ML_SW_UI();
      
      Fl_Double_Window *main_window;
      Fl_Input         *file_cut   ;
      Fl_Input         *sim_outfile;
      Fl_Value_Input   *duration   ;  
      Hippo_Widget            *hippo_w      ;
      Import_Data_Widget      *import_w     ;
      Signal_Widget           *signal_w     ;
      Select_Signal_Widget    *select_w     ;
      Swarm_Parameters_Widget *swarm_param_w;
      Swarm_Widget            *swarm_w;

      string Project_Directory; 

      void Uknown_Param_Get(Likelihood *lkld);
      vector<int> Uknown_Param_Set(Likelihood *lkld, Hippocamp *hip);
      void Project_Directory_Set(const string & dir);

      void      cb_simulate_i(Fl_Button*, void*);
      static void cb_simulate(Fl_Button*, void*);
      void           cb_Cut_i(Fl_Button*, void*);
      static void      cb_Cut(Fl_Button*, void*);
      void      cb_file_cut_i(Fl_Input*, void*);
      static void cb_file_cut(Fl_Input*, void*);
      void          cb_save_i(Fl_Button*, void*);
      static void     cb_save(Fl_Button*, void*);
      void          cb_load_i(Fl_Button*, void*);
      static void     cb_load(Fl_Button*, void*);
      void          cb_dir_i(Fl_Button*, void*);
      static void     cb_dir(Fl_Button*, void*);
      void          cb_bounds_i(Fl_Button*, void*);
      static void     cb_bounds(Fl_Button*, void*);

      void show(int argc,char **argv);


};
#endif
