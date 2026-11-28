#include "import_data_widget.h"

void Import_Data_Widget::Project_Directory_Set(const string &dir)
{
      Project_Directory=dir;
}

void Import_Data_Widget::Cut(const char* file_cut)
{
            BiDimPlot<double> p;
	    vector<vector<double> > V;
	    int i, N;
	    string s1,s2;
	    char buff[32];
	    if(!gpv_eeg.Cut(p,"SEEG signal"))
		  {
		  
			N=p.y.size();
			for (i=0;i<N;i++)
			      V.push_back(vector<double>(1,p.y[i]));
			
			s1=("# ");
			s1+=file_to_segment;
			sprintf(buff," from %f to %f",p.x[0],p.x[N-1]);
			s1+=buff;	    
			
			
			save_signal(V,file_cut,s1.c_str());
		  }
}


void Import_Data_Widget::cb_Import_i(Fl_Button*, void*) {
      vector<vector<double> > V;
      vector<double> y;
      int i;
      double m;
      string s1=Project_Directory;
      string s2="# Imported Signal File :";
      Fl_File_Chooser	*fc = new Fl_File_Chooser(Project_Directory.c_str(), "*", Fl_File_Chooser::SINGLE, "Fl_File_Chooser Test");

      fc->show();

      while (fc->visible())
	    Fl::wait();

      s1+="/";
      s1+=file_to_import->value();
      if(fc->count() == 1)
	    {
		  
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
	    }
}

void Import_Data_Widget::cb_Import(Fl_Button* o, void* v) 
{
  ((Import_Data_Widget*)(o->parent()))->cb_Import_i(o,v);
}

void Import_Data_Widget::cb_pan_plotter_i(Fl_Slider* o, void*) 
{
  gpv_eeg.MoveX((float)o->value());
}
void Import_Data_Widget::cb_pan_plotter(Fl_Slider* o, void* v) 
{
  ((Import_Data_Widget*)(o->parent()))->cb_pan_plotter_i(o,v);
}

void Import_Data_Widget::cb_zoom_i(Fl_Roller* o, void*) 
{
  gpv_eeg.ZoomX((float)o->value());
}

void Import_Data_Widget::cb_zoom(Fl_Roller* o, void* v) 
{
  ((Import_Data_Widget*)(o->parent()))->cb_zoom_i(o,v);
}

void Import_Data_Widget::cb_Replot_i(Fl_Button*, void*) 
{
      gpv_eeg.Replot();
      pan_plotter->value(pan_plotter->maximum()/2.);
      zoom->value(1.);
}

void Import_Data_Widget::cb_Replot(Fl_Button* o, void* v) 
{
      ((Import_Data_Widget*)(o->parent()))->cb_Replot_i(o,v);
}

Import_Data_Widget::Import_Data_Widget(int X, int Y, int W, int H, const char *L)
      : Fl_Group(0, 0, W, H, L) {

      Project_Directory=".";
      { Fl_Button* o = new Fl_Button(15, 25, 95, 20, "Import");
	    o->color((Fl_Color)166);
	    o->labelsize(12);
	    o->callback((Fl_Callback*)cb_Import);
	    file_to_segment=NULL;
      } // Fl_Button* o
      
      { pan_plotter = new Fl_Slider(15, 71, 440, 16, "position");
	    pan_plotter->type(5);
	    pan_plotter->box(FL_PLASTIC_THIN_DOWN_BOX);
	    pan_plotter->color((Fl_Color)166);
	    pan_plotter->selection_color(FL_DARK_BLUE);
	    pan_plotter->labelsize(12);
	    pan_plotter->maximum(8);
	    pan_plotter->step(0.001);
	    pan_plotter->value(4);
	    pan_plotter->callback((Fl_Callback*)cb_pan_plotter);
	    pan_plotter->align(FL_ALIGN_RIGHT);
      } // Fl_Slider* pan_plotter

      { zoom = new Fl_Roller(15, 88, 440, 17, "zoom");
	    zoom->type(1);
	    zoom->color((Fl_Color)158);
	    zoom->labelsize(12);
	    zoom->minimum(1);
	    zoom->maximum(1000);
	    zoom->step(0.05);
	    zoom->value(1);
	    zoom->callback((Fl_Callback*)cb_zoom);
	    zoom->align(FL_ALIGN_RIGHT);
      } // Fl_Roller* zoom

      { Fl_Button* o = new Fl_Button(370, 25, 95, 20, "Replot");
	    o->color((Fl_Color)166);
	    o->labelsize(12);
	    o->callback((Fl_Callback*)cb_Replot);
      } // Fl_Button* o

      { Fl_Input* o = file_to_import = new Fl_Input(190, 28, 150, 22, "File Name");
	    file_to_import->labelsize(12);
	    file_to_import->textsize(11);
	    o->value("SEEG_SIGNAL.dat");
      } // Fl_Input* file_to_import

      position(X, Y);
      end();
}
