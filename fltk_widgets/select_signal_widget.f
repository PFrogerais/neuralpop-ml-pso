# data file for the Fltk User Interface Designer (fluid)
version 1.0108 
header_name {.h} 
code_name {.cxx}
widget_class {Project_Directory=".";} Select_Signal_Widget {open
  xywh {106 51 415 210} type Double box UP_BOX
  code3 {Project_Directory=".";} visible position_relative
} {
  Fl_Button {} {
    label Add
    callback {int i=f_browse->value();
if(i!=0){
	const char *filename=f_browse->text(i);
	string s(filename);
	
	if(s.find(".dat")!=string::npos)
		Add_Signal(filename);
	else
		fl_message("This is not a *.dat file !");
}}
    xywh {5 145 200 20} box THIN_UP_BOX color 7 labelsize 12
    code0 {\#include <FL/fl_ask.H>}
    code1 {\#include <string>}
  }
  Fl_Button {} {
    label Remove
    callback {int i=signals->value();
signals->remove(i);}
    xywh {210 145 200 20} box THIN_UP_BOX color 7 labelsize 12
  }
  Fl_Browser signals {
    callback {int i=o->value();
if(i!=0){
	const char* filename = o->text(i);

	plot(filename);
}} selected
    xywh {210 15 200 125} type Hold box DOWN_BOX color 26 labelsize 12 align 1 textsize 12
  }
  Fl_File_Browser f_browse {
    xywh {5 15 200 125} type Hold box DOWN_BOX color 26 labelsize 12 textsize 12
    code0 {o->load(Project_Directory.c_str());}
    code1 {o->filter("*.dat");}
  }
  Fl_Button {} {
    label Del
    callback {int i=f_browse->value();
if(i!=0){
	const char *filename=f_browse->text(i);
	string s(filename);
	if(s.find(".dat")!=string::npos)
		s=Project_Directory+"/"+s;
		remove(s.c_str());
}
Update_Browse();}
    xywh {5 170 200 20} box THIN_UP_BOX color 7 labelsize 12
    code0 {\#include <FL/fl_ask.H>}
  }
  Fl_Button {} {
    label update
    callback {Update_Browse();}
    xywh {210 170 200 20} box THIN_UP_BOX color 7 labelsize 12
  }
} 

decl {string Project_Directory;} {public
} 
