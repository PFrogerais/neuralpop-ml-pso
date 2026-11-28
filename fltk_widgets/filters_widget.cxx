#include "filters_widget.h"

void Filters_Widget::CB_Models(Fl_Browser* o, void*)
{
      if(o->value() ==0)
	    o->value(4);
}


void Filters_Widget::cb_models(Fl_Browser* o, void *v)
{
      ((Filters_Widget*)(v))->CB_Models(o,v);
}


void Filters_Widget::CB_Filters(Fl_Browser* o, void* v) {

      int f=o->value();

      switch(f)
	    {
	    case 1:
		  MC_Param->hide();
		  UKF_Param->hide();
		  break;
	    case 2:
		  MC_Param->show();
		  UKF_Param->hide();
		  break;
	    case 3:
		  MC_Param->hide();
		  UKF_Param->show();
		  break;
	    case 4:
		  MC_Param->show();
		  UKF_Param->hide();
		  break;
	    default :
		  o->value(4);
		  MC_Param->show();
		  UKF_Param->hide();
		  break;
	    }
}


void Filters_Widget::cb_filters(Fl_Browser* o, void* v) {
      ((Filters_Widget*)(v))->CB_Filters(o,v);
}


int Filters_Widget::Filtering(const char * filename_in, const char *filename_out)
{
      
      vector<vector<double> > Y;
      vector<vector<double> > X;
      vector<vector<double> > Xp;
      int k,i,kmax;

	    
      if(Make_Filter())
	    {
		  
		  if(!load_signal(Y,filename_in))
			{
			      
			      kmax=Y.size();
			      Filter->Init();
                              X.push_back(Filter->ExpectedGet());
			      for (k=0; k<kmax-1; k++)
				    {
					  Filter->FilterUpdate(Y[k+1]);
					  X.push_back(Filter->ExpectedGet());	
					  Xp.push_back(Filter->PredictionGet());	
				    }
			      cout<<Filter->LikelihoodGet()<<endl;
                              save_signal(Xp,"prediction.dat");
			      if(save_signal(X,filename_out) )
				    {
					  cout<<"error : bad file_out "<<endl;
					  return 1;
				    }
			}
		  else
			{
			      cout<<"error : bad file_in "<<endl;
			      return 1;
			}
	    }
      else
	    {
		  cout<<"error: bad combination or no model load "<<endl;
		  return 1;
	    }
      
      return 0;
}



void Filters_Widget::Set_Model(Hippocamp  *m)
{
      model = m;

}



bool Filters_Widget::Make_Filter(void){

      Gaussian_Nonlinear_Model *gnl_m;
      SI_Sampler<double, long double> *sampler;
      int f = Filters->value();
      int m =  Models->value();
      int i;
      bool flag =true;
      if (model == NULL)
	    {
		  cout<<"error : No model loaded"<<endl;
		  return 1;
	    }
      switch(m)
	    {
	    case 1 :
		  gnl_m = new Euler_CD_Model(model,(int)a->value());
		  break;
            case 2 :
		  gnl_m = new Heun_CD_Model(model,(int)a->value());
		  break;			
	    case 3 :
		  gnl_m = new SRK4_CD_Model(model,(int)a->value());
		  break;	
	    case 4 :
		  gnl_m = new Ozaki_CD_Model(model,(int)a->value());
		  break;			
	    default :
		  flag = false;
		  break;
	    }


      switch(f)
	    {
	    case 1:
		  Filter = new Extended_Kalman_Filter<double>(gnl_m);
		  break;
	    case 2:
		  sampler = new Optimal_Sampler<double,long double> (gnl_m);
		  Filter = new SISRfilter<double,long double>((int)(Ns->value()),Rc->value(),(int)Seed->value(),sampler);
		  break;
	    case 3:
		  Filter = new UnscentedKalman(gnl_m,Alpha->value());
		  break;
	    case 4:
		  sampler = new Bootstrap_Sampler<double,long double> (gnl_m);
		  Filter = new SISRfilter<double,long double>((int)(Ns->value()),Rc->value(),(int)Seed->value(),sampler);
		  break;
		  
	    default:
		  flag = false;
		  break;
	    }
      return flag;
}



Filters_Widget::Filters_Widget(int X, int Y, int W, int H, const char *L): 
      Fl_Group(0, 0, W, H, L) 
{
      model = NULL;
      { Fl_Group* o = new Fl_Group(5, 40, 470, 200, "Filtering");
	    o->box(FL_DOWN_BOX);
	    { Filters = new Fl_Browser(15, 55, 130, 120, "Filters");
		  Filters->type(2);
		  Filters->add("EKF");
		  Filters->add("Optimal");
		  Filters->add("UKF");
		  Filters->add("Bootstrap");
		  Filters->value(4);
		  Filters->callback((Fl_Callback*)cb_filters,this);
	    } // Fl_Browser* Filters


	    { MC_Param = new Fl_Group(165, 60, 140, 100, "MC Methods");
		  MC_Param->labelsize(12);
		  { Rc = new Fl_Value_Input(235, 60, 55, 20, "Rc");
			Rc->value(0.75);
		  } // Fl_Value_Input* Rc
		  { Seed = new Fl_Value_Input(235, 85, 55, 20, "Seed");
		  } // Fl_Value_Input* Seed
		  { Ns = new Fl_Value_Input(235, 110, 55, 20, "Sample");
			Ns->value(50);
		  } // Fl_Value_Input* Ns
		  {init_draw_mode = new Fl_Choice(235,135,55,20,"init draw :");
			init_draw_mode->add("gaussian");
			init_draw_mode->add("noiseless");
			init_draw_mode->add("noisy");
			init_draw_mode->value(1);
		  }
		  MC_Param->end();
	    } // Fl_Group* MC_Param

	    { UKF_Param = new Fl_Group(165, 60, 140, 70, "UKF");
		  UKF_Param->labelsize(12);
		  UKF_Param->hide();
		  { Alpha = new Fl_Value_Input(235, 60, 55, 20, "alpha");
			Alpha->value(0.5);
		  } // Fl_Value_Input* Alpha
		  UKF_Param->end();
	    } // Fl_Group* UKF_Param

	    { Models = new Fl_Browser(320, 55, 130, 70, "Models");
		  Models->type(2);
		  Models->add("Euler");
		  Models->add("Heun");
		  Models->add("SRK4");
		  Models->add("Ozaki");
		  Models->callback((Fl_Callback*)cb_models,this);
		  Models->value(1);
	    } // Fl_Browser* Models
	    { a = new Fl_Value_Input(380, 145, 55, 20, "a=");
		  a->value(1);
	    } // Fl_Value_Input* a
	    o->end();
      } // Fl_Group* o
      position(X, Y);
      end();
}


bool Filters_Widget::Save(ofstream &file){
      file<<Models->value()<<endl;
      file<<Filters->value()<<endl;
      file<<Rc->value()<<endl;
      file<<Seed->value()<<endl;
      file<<Ns->value()<<endl;
      file<<Alpha->value()<<endl;
      file<<a->value()<<endl;
      model->Save(file);
      if(!Make_Filter())
	    Filter->Save(file);
      else
	    return 1;

      return 0;

}
bool Filters_Widget::Load(ifstream &file){
      int k;
      double x;
      file>>k;
      Models->value(k);
      file>>k;
      Filters->value(k);
      file>>x;
      Rc->value(x);
      file>>x;
      Seed->value(x);
      file>>x;
      Ns->value(x);
      file>>x;
      Alpha->value(x);
      file>>x;
      a->value(x);
      file>>x;
      model->Load(file);
      if(!Make_Filter())
	    Filter->Load(file);
      else
	    return 1;

      return 0;
}
