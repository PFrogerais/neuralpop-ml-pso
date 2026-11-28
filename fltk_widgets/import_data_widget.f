# data file for the Fltk User Interface Designer (fluid)
version 1.0108 
header_name {.h} 
code_name {.cxx}
widget_class Import_Data_Widget {open selected
  xywh {39 276 508 123} type Double visible position_relative
} {
  Fl_Button {} {
    label Import
    callback {vector<vector<double> > V;
vector<double> y;
int i;
double m;
string s1=Project_Directory;
string s2="\# Imported Signal File :";
Fl_File_Chooser	*fc = new Fl_File_Chooser(Project_Directory.c_str(), "*", Fl_File_Chooser::SINGLE, "Fl_File_Chooser Test");
fc->show();

while (fc->visible())
	Fl::wait();

s1+="/";
s1+=file_to_import->value();
if(fc->count() == 1){

	file_to_segment=fc->value();
	s2+=file_to_segment;

	load_signal(V,file_to_segment);
	gpv_eeg.Clear();
	gpv_eeg.AddPlot(1.,V,"SEEG signal");
	
	m=(double)V.size();
	pan_plotter->maximum(m);
	pan_plotter->value(m/2);
	zoom->value(1.);
	gpv_eeg.Replot();
	
	save_signal(V,s1.c_str(),s2.c_str());
	Update_Browse();
}}
    xywh {15 25 95 20} color 166 labelsize 12
    code0 {\#include <FL/Fl_File_Chooser.H>}
    code1 {file_to_segment=NULL;}
  }
  Fl_Slider pan_plotter {
    label position
    callback {gpv_eeg.MoveX((float)o->value());}
    xywh {15 71 440 16} type {Horz Knob} box PLASTIC_THIN_DOWN_BOX color 166 selection_color 136 labelsize 12 align 8 maximum 8 step 0.001 value 4
  }
  Fl_Roller zoom {
    label zoom
    callback {gpv_eeg.ZoomX((float)o->value());}
    xywh {15 88 440 17} type Horizontal color 158 labelsize 12 align 8 minimum 1 maximum 1000 step 0.05 value 1
  }
  Fl_Button {} {
    label Replot
    callback {gpv_eeg.Replot();
pan_plotter->value(pan_plotter->maximum()/2.);
zoom->value(1.);}
    xywh {370 25 95 20} color 166 labelsize 12
  }
  Fl_Input file_to_import {
    label {File Name}
    xywh {190 28 150 22} labelsize 12 textsize 11
    code0 {o->value("SEEG_SIGNAL.dat");}
  }
} 

decl {vector<string> Project_Directory;} {} 
