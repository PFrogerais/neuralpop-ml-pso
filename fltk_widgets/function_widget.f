# data file for the Fltk User Interface Designer (fluid)
version 1.0108 
header_name {likelihood_widget.h} 
code_name {likelihood_widget.cxx}
widget_class Likelihood_Widget {open selected
  xywh {1195 786 285 124} type Double box UP_BOX color 53 labelcolor 56 visible position_relative
} {
  Fl_Check_Browser Param {
    label Parameters
    xywh {110 5 170 95}
  }
  Fl_Value_Input Min {
    label {Min :}
    xywh {45 5 50 20}
  }
  Fl_Value_Input Max {
    label {Max :}
    xywh {45 40 50 20}
  }
  Fl_Value_Input N {
    label {N :}
    xywh {45 80 50 20}
  }
} 
