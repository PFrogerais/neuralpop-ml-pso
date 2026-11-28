#include "EKF_ML_SW.h"


void EKF_ML_SW_UI::cb_bounds_i(Fl_Button*, void*)
{
      Swarm_Parameters P=swarm_param_w->Get_Swarm_Parameters();
      
      swarm_w->Set_Bounds(P.Xmin,P.Xmax);
}

void EKF_ML_SW_UI::cb_bounds(Fl_Button *o, void *v)
{
      ((EKF_ML_SW_UI*)(v))->cb_bounds_i(o,v);
}

void EKF_ML_SW_UI::Uknown_Param_Get(Likelihood *lkld)
{

      Hippocamp *hip = hippo_w->Get_Hippocamp();
      double    *p   = &(hip->P.A);
      int i, N;
      vector<int> V = swarm_param_w->Get_Selected();

      N= V.size();
      lkld->UParamClear();
      for( i=0; i<N; i++)
	    {
		  lkld->UParamAdd(p+V[i]);
		  cout<<V[i]<<endl;

	    }
}

vector<int> EKF_ML_SW_UI::Uknown_Param_Set(Likelihood *lkld,Hippocamp *hip )
{

      double    *p   = &(hip->P.A);
      int i, N;
      vector<int> V ;

      N= lkld->Theta.size();

      for (i=0; i<N; i++)
	    {
		  V.push_back((lkld->Theta[i]) - p);
		  cout<<V[i]<<endl;
	    }
      return V;
}

void EKF_ML_SW_UI::cb_simulate_i(Fl_Button*, void*) 
{
      vector<dcovector> DB;
      double T= duration->value();
      Hippocamp *hip = hippo_w->Get_Hippocamp();
      int res = (int)hippo_w->resolution->value();
      SRK4_CD_Model *d= new SRK4_CD_Model(hip,res);
      vector<vector<double> > X;
      vector<vector<double> > Y;
      
      d->Init();
      d->R0.zero();    
      
      hippo_w->Draw_Input(DB,T);
      d->Simulate(DB,res,X,Y);
    
      save_signal(Y,((Project_Directory+"/")+(char*)sim_outfile->value()).c_str(),"# Simulated output Signal");

      delete d;
}

void EKF_ML_SW_UI::cb_simulate(Fl_Button* o, void* v) 
{
  ((EKF_ML_SW_UI*)(o->parent()->parent()->parent()->user_data()))->cb_simulate_i(o,v);
}

void EKF_ML_SW_UI::cb_Cut_i(Fl_Button*, void*) 
{
  import_w->Cut(((Project_Directory+"/")+file_cut->value()).c_str());
}
void EKF_ML_SW_UI::cb_Cut(Fl_Button* o, void* v) 
{
  ((EKF_ML_SW_UI*)(o->parent()->parent()->parent()->user_data()))->cb_Cut_i(o,v);
}

void EKF_ML_SW_UI::cb_file_cut_i(Fl_Input*, void*) {
  cout<<"simulation"<<endl;
}
void EKF_ML_SW_UI::cb_file_cut(Fl_Input* o, void* v) {
  ((EKF_ML_SW_UI*)(o->parent()->parent()->parent()->user_data()))->cb_file_cut_i(o,v);
}

void EKF_ML_SW_UI::cb_save_i(Fl_Button*, void*) 
{
      vector<vector<double> >        *Y      = NULL;
      Hippocamp                      *hip    = hippo_w->Get_Hippocamp();
      SRK4_CD_Model                  *d      = new SRK4_CD_Model(hip,1);
      Extended_Kalman_Filter<double> *filter = new Extended_Kalman_Filter<double>(d);
      Likelihood                     *lkld   = new Likelihood(Y,filter);
      string   s=(Project_Directory+"/project.conf");
      ofstream file(s.c_str());
      
      file<<swarm_param_w->Unknown_Param_Get()<<endl;
      lkld->Save(file);
      Uknown_Param_Get(lkld);
      save_unknown_parameters(lkld,&(hip->P.A),file);
      save_signals_name(select_w->Get_Signals(),file);
      save_swarm_parameters(swarm_param_w->Get_Swarm_Parameters(),file);
      file.close();
      
      delete lkld;
      delete filter;
      delete d;      
}

void EKF_ML_SW_UI::cb_save(Fl_Button* o, void* v) 
{
  ((EKF_ML_SW_UI*)(o->parent()->user_data()))->cb_save_i(o,v);
}

void EKF_ML_SW_UI::cb_load_i(Fl_Button*, void*) 
{
      vector<vector<double> > *Y=NULL;

      Hippocamp                      *hip    = new Hippocamp;
      SRK4_CD_Model                  *d      = new SRK4_CD_Model(hip,1);
      Extended_Kalman_Filter<double> *filter = new Extended_Kalman_Filter<double>(d);
      Likelihood                     *lkld   = new Likelihood(Y,filter);

      string s=(Project_Directory+"/project.conf");
      ifstream file(s.c_str());
      Swarm_Parameters swp;
      vector<string>  sigs;
      vector<int> v;

      getline(file,s);

      lkld->Load(file);

      load_unknown_parameters(lkld,&(hip->P.A),file);

      v=Uknown_Param_Set(lkld,hip);

      load_signals_name(sigs,file);
      
      select_w->Set_Signals(sigs);

      load_swarm_parameters(swp,file);

      swarm_param_w->Set_Swarm_Parameters(swp,v);
      hippo_w->Set_Hippocamp(hip);

      file.close();

      delete lkld;
      delete filter;
      delete d;      
}
void EKF_ML_SW_UI::cb_load(Fl_Button* o, void* v) 
{
  ((EKF_ML_SW_UI*)(o->parent()->user_data()))->cb_load_i(o,v);
}


void EKF_ML_SW_UI::cb_dir(Fl_Button* o, void* v) 
{
  ((EKF_ML_SW_UI*)(o->parent()->user_data()))->cb_dir_i(o,v);
}

void EKF_ML_SW_UI::Project_Directory_Set(const string &dir)
{
      Project_Directory=dir;
      signal_w->Update_Browser(Project_Directory);
      select_w->Update_Browser(Project_Directory);
      import_w->Project_Directory_Set(Project_Directory);
      
}
void EKF_ML_SW_UI::cb_dir_i(Fl_Button*, void*) 
{
      char *dir;
      string s;
      dir = fl_dir_chooser("Choose a new project file", NULL);
      if(dir)
	    {
		  s+=dir;
		  cout<<s<<endl;
		  if(s.size())
			Project_Directory_Set(s.c_str());
	    }
      
}
EKF_ML_SW_UI::EKF_ML_SW_UI() {
      Project_Directory=".";
      { main_window = new Fl_Double_Window(1000, 566);
	    main_window->user_data((void*)(this));
	    { Fl_Tabs* o = new Fl_Tabs(25, 25, 525, 500);
		  o->box(FL_FLAT_BOX);
		  { Fl_Group* o = new Fl_Group(30, 55, 520, 470, "Hippocamp");
			o->labelsize(12);
			o->align(33);
			o->hide();
			{ hippo_w = new Hippo_Widget(35, 65, 505, 360);
			      hippo_w->box(FL_FLAT_BOX);
			      hippo_w->color((Fl_Color)51);
			      hippo_w->selection_color(FL_BACKGROUND_COLOR);
			      hippo_w->labeltype(FL_NORMAL_LABEL);
			      hippo_w->labelfont(0);
			      hippo_w->labelsize(14);
			      hippo_w->labelcolor(FL_FOREGROUND_COLOR);
			      hippo_w->align(FL_ALIGN_TOP);
			      hippo_w->when(FL_WHEN_RELEASE);
			      hippo_w->end();
			} // Hippo_Widget* hippo_w

			{ Fl_Button* o = new Fl_Button(425, 465, 80, 20, "simulate");
			      o->box(FL_THIN_UP_BOX);
			      o->labelsize(12);
			      o->callback((Fl_Callback*)cb_simulate);
			} // Fl_Button* o

			{ sim_outfile = new Fl_Input(260, 465, 120, 20, "file :");
			      sim_outfile->labelsize(12);
			      sim_outfile->textsize(11);
			} // Fl_Input* sim_outfile

			{ duration = new Fl_Value_Input(140, 465, 50, 20, "T:");
			      duration->labelsize(12);
			      duration->textsize(11);
			} // Fl_Value_Input* o
			o->end();

		  } // Fl_Group* o
		  { Fl_Group* o = new Fl_Group(30, 55, 520, 470, "Import Data");
			o->labelsize(12);
			o->hide();
			{ import_w = new Import_Data_Widget(30, 75, 508, 123);
			      import_w->box(FL_ENGRAVED_BOX);
			      import_w->color(FL_DARK1);
			      import_w->selection_color(FL_BACKGROUND_COLOR);
			      import_w->labeltype(FL_NORMAL_LABEL);
			      import_w->labelfont(0);
			      import_w->labelsize(14);
			      import_w->labelcolor(FL_FOREGROUND_COLOR);
			      import_w->align(FL_ALIGN_TOP);
			      import_w->when(FL_WHEN_RELEASE);
			      import_w->end();
			} // Import_Data_Widget* import_w
			{ Fl_Button* o = new Fl_Button(360, 210, 80, 20, "Cut");
			      o->box(FL_THIN_UP_BOX);
			      o->labelsize(12);
			      o->callback((Fl_Callback*)cb_Cut);
			} // Fl_Button* o
			{ file_cut = new Fl_Input(225, 210, 120, 20, "file :");
			      file_cut->labelsize(12);
			      file_cut->textsize(11);
			      file_cut->callback((Fl_Callback*)cb_file_cut);
			} // Fl_Input* file_cut
			{ signal_w = new Signal_Widget(50, 270, 470, 220);
			      signal_w->box(FL_NO_BOX);
			      signal_w->color(FL_BACKGROUND_COLOR);
			      signal_w->selection_color(FL_BACKGROUND_COLOR);
			      signal_w->labeltype(FL_NORMAL_LABEL);
			      signal_w->labelfont(0);
			      signal_w->labelsize(14);
			      signal_w->labelcolor(FL_FOREGROUND_COLOR);
			      signal_w->align(FL_ALIGN_TOP);
			      signal_w->when(FL_WHEN_RELEASE);
			      signal_w->end();
			} // Signal_Widget* signal_w
			o->end();
		  } // Fl_Group* o

		  { Fl_Group* o = new Fl_Group(30, 55, 520, 470, "Swarm Analyse");
			o->labelsize(12);
			o->hide();
			{ swarm_w = new Swarm_Widget(40, 60, 300, 273);
			      swarm_w->box(FL_DOWN_BOX);
			      swarm_w->color((Fl_Color)166);
			      swarm_w->selection_color(FL_BACKGROUND_COLOR);
			      swarm_w->labeltype(FL_NORMAL_LABEL);
			      swarm_w->labelfont(0);
			      swarm_w->labelsize(14);
			      swarm_w->labelcolor(FL_FOREGROUND_COLOR);
			      swarm_w->align(FL_ALIGN_TOP);
			      swarm_w->when(FL_WHEN_RELEASE);
			} // Swarm_Widget* swarm_wgt			

			{ Fl_Button* o = new Fl_Button(40, 350, 80, 20, "set bounds");
			      o->box(FL_THIN_UP_BOX);
			      o->labelsize(12);
			      o->callback((Fl_Callback*)cb_bounds,this);
			} // Fl_Button* o

			o->end();
		  } // Fl_Group* o

		  { Fl_Group* o = new Fl_Group(30, 55, 520, 470, "The model");
			{ Fl_Group* o = new Fl_Group(30, 100, 515, 355);
			      o->box(FL_DOWN_BOX);
			      o->image(image_model);
			      o->align(FL_ALIGN_CENTER|FL_ALIGN_INSIDE);
			      o->end();
			} // Fl_Group* o
			o->end();
		  } // Fl_Group* o
		  o->end();
	    } // Fl_Tabs* o
	    
	    { select_w = new Select_Signal_Widget(570, 25, 415, 210, "select signal");
		  select_w->box(FL_EMBOSSED_BOX);
		  select_w->color((Fl_Color)25);
		  select_w->selection_color(FL_BACKGROUND_COLOR);
		  select_w->labeltype(FL_NORMAL_LABEL);
		  select_w->labelfont(0);
		  select_w->labelsize(12);
		  select_w->labelcolor(FL_FOREGROUND_COLOR);
		  select_w->align(FL_ALIGN_TOP);
		  select_w->when(FL_WHEN_RELEASE);
		  select_w->end();
	    } // Select_Signal_Widget* select_w

	    { swarm_param_w = new Swarm_Parameters_Widget(570, 265, 410, 260, "Swarm Algorithm");
		  swarm_param_w->box(FL_EMBOSSED_BOX);
		  swarm_param_w->color((Fl_Color)17);
		  swarm_param_w->selection_color(FL_BACKGROUND_COLOR);
		  swarm_param_w->labeltype(FL_NORMAL_LABEL);
		  swarm_param_w->labelfont(0);
		  swarm_param_w->labelsize(12);
		  swarm_param_w->labelcolor(FL_FOREGROUND_COLOR);
		  swarm_param_w->align(FL_ALIGN_TOP);
		  swarm_param_w->when(FL_WHEN_RELEASE);
		  swarm_param_w->Add("A",0.,50.);
		  swarm_param_w->Add("B",0.,50.);
		  swarm_param_w->Add("G",0.,50.);
		  swarm_param_w->Add("a",0.,200.);
		  swarm_param_w->Add("b",0.,100.);
		  swarm_param_w->Add("g",0.,350.);
		  swarm_param_w->Add("MOY",0.,500.);
		  swarm_param_w->Add("SIG",0.,100.);
		  swarm_param_w->Add("GPH",-20,20.);
		  swarm_param_w->Add("C1",0.,200.);
		  swarm_param_w->Add("C2",0.,200.);
		  swarm_param_w->Add("C3",0.,50.);
		  swarm_param_w->Add("C4",0.,50.);
		  swarm_param_w->Add("C5",0.,50.);
		  swarm_param_w->Add("C5",0.,30.);
		  swarm_param_w->Add("C7",0.,200.);
		  swarm_param_w->Add("v0",0.,20.);
		  swarm_param_w->Add("e0",0.,5.);
		  swarm_param_w->Add("r",0.,3.);
		  swarm_param_w->Add("To",0.,1.);
		  swarm_param_w->Add("sig_v2",0.,10.);
		  swarm_param_w->end();
	    } // Swarm_Parameters_Widget* swarm_param_w

	    { Fl_Button* o = new Fl_Button(30, 530, 90, 20, "save");
		  o->box(FL_THIN_UP_BOX);
		  o->labelsize(12);
		  o->callback((Fl_Callback*)cb_save);
	    } // Fl_Button* o

	    { Fl_Button* o = new Fl_Button(145, 530, 90, 20, "load");
		  o->box(FL_THIN_UP_BOX);
		  o->labelsize(12);
		  o->callback((Fl_Callback*)cb_load);
	    } // Fl_Button* o

	    { Fl_Button* o = new Fl_Button(260, 530, 90, 20, "dir ...");
		  o->box(FL_THIN_UP_BOX);
		  o->labelsize(12);
		  o->callback((Fl_Callback*)cb_dir);
	    } // Fl_Button* o

	    main_window->end();
      } // Fl_Double_Window* main_window
}

void EKF_ML_SW_UI::show(int argc,char **argv) {
      if(argc == 2)
	    {
		  Project_Directory= argv[1];
	    }
      main_window->show(argc,argv);
}
