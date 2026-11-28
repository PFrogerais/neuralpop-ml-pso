#include "swarm_parameters_widget.h"

string Swarm_Parameters_Widget::Unknown_Param_Get(void)
{
      int i;
      int N=Param_Browser->nitems();
      string s="#";

      for (i=1; i<=N; i++)
	    {
		  if(Param_Browser->checked(i))
			{
			      s+=" ";
			      s+=Param_Browser->text(i);
			}
	    }
      return s;
}

vector<int> Swarm_Parameters_Widget::Get_Selected(void)
{
      int i;
      vector<int> V;
      int N=Param_Browser->nitems();
      for (i=1; i<=N; i++)
	    if(Param_Browser->checked(i))
		  V.push_back(i-1);
      return V;
}


Swarm_Parameters Swarm_Parameters_Widget::Get_Swarm_Parameters(void)
{
      int i;
      int N=Param_Browser->nitems();

      Parameters.Xmin.clear();
      Parameters.Xmax.clear();
      for (i=1; i<=N; i++)
	    {
		  if(Param_Browser->checked(i))
			{
			      Parameters.Xmin.push_back(min[i-1]);
			      Parameters.Xmax.push_back(max[i-1]);
			}
	    }

      Parameters.Nadv    = (int)Advisors->value();
      Parameters.Np      = (int)Particles->value();
      Parameters.Phi     = Phi->value();
      Parameters.itmax   = (int)itmax->value();
      Parameters.dev_min = Deviation->value();
      
      return Parameters;
}


void Swarm_Parameters_Widget::Set_Swarm_Parameters(const Swarm_Parameters &P,const vector<int> &V )
{
      int i;
      int N;

      Parameters=P;
      Advisors->value(P.Nadv);
      Particles->value(P.Np);
      Phi->value(P.Phi);
      itmax->value(P.itmax);
      Deviation->value( P.dev_min);

      N=V.size();
      Param_Browser->check_none();
      for (i=0; i< N; i++)
	    {
		  Param_Browser->set_checked(V[i]+1);
		  min[V[i]] = P.Xmin[i];
		  max[V[i]] = P.Xmax[i];
		  
	    }
}

void Swarm_Parameters_Widget::Add(const char * name, const double &xmin, const double &xmax)
{
      Param_Browser->add(name);
      min.push_back(xmin);
      max.push_back(xmax);
}

void Swarm_Parameters_Widget::cb__i(Fl_Check_Browser*, void*) 
{
      int i=Param_Browser->value();
      if(i>0 && i<=min.size())
	    {
		  Min->value(min[i-1]);
		  Max->value(max[i-1]);
	    }
}

void Swarm_Parameters_Widget::cb_(Fl_Check_Browser* o, void* v) 
{
      ((Swarm_Parameters_Widget*)(o->parent()))->cb__i(o,v);
}

void Swarm_Parameters_Widget::cb_Min_i(Fl_Value_Input*, void*) 
{
      int i=Param_Browser->value();
      if(i>0 && i<=min.size())
	    min[i-1]=Min->value();
}

void Swarm_Parameters_Widget::cb_Min(Fl_Value_Input* o, void* v) 
{
      ((Swarm_Parameters_Widget*)(o->parent()))->cb_Min_i(o,v);
}

void Swarm_Parameters_Widget::cb_Max_i(Fl_Value_Input*, void*) 
{
      int i=Param_Browser->value();
      if(i>0 && i<=max.size())
	    max[i-1]=Max->value();
}

void Swarm_Parameters_Widget::cb_Max(Fl_Value_Input* o, void* v) 
{
  ((Swarm_Parameters_Widget*)(o->parent()))->cb_Max_i(o,v);
}

Swarm_Parameters_Widget::Swarm_Parameters_Widget(int X, int Y, int W, int H, const char *L)
  : Fl_Group(0, 0, W, H, L) 
{
      { Param_Browser = new Fl_Check_Browser(25, 15, 135, 145);
	    Param_Browser->type(3);
	    Param_Browser->labelsize(12);
	    Param_Browser->textsize(12);
	    Param_Browser->callback((Fl_Callback*)cb_);
	    Param_Browser->when(FL_WHEN_RELEASE);
      } // Fl_Check_Browser* o

      { Min = new Fl_Value_Input(75, 165, 85, 20, "Min");
	    Min->labelsize(12);
	    Min->textsize(12);
	    Min->callback((Fl_Callback*)cb_Min);
      } // Fl_Value_Input* Min

      { Max = new Fl_Value_Input(75, 190, 85, 20, "Max");
	    Max->labelsize(12);
	    Max->textsize(12);
	    Max->callback((Fl_Callback*)cb_Max);
      } // Fl_Value_Input* Max

      { Deviation = new Fl_Value_Input(260, 150, 60, 20, "Deviation");
	    Deviation->labelsize(12);
	    Deviation->textsize(12);
      } // Fl_Value_Input* Deviation

      { itmax = new Fl_Value_Input(260, 120, 60, 20, "iterations");
	    itmax->labelsize(12);
	    itmax->textsize(12);
      } // Fl_Value_Input* itmax

      { Advisors = new Fl_Value_Input(260, 90, 60, 20, "Advisors");
	    Advisors->labelsize(12);
	    Advisors->textsize(12);
      } // Fl_Value_Input* Advisors

      { Phi = new Fl_Value_Input(260, 30, 60, 20, "phi");
	    Phi->labelsize(12);
	    Phi->textsize(12);
      } // Fl_Value_Input* Particles

      { Particles = new Fl_Value_Input(260, 60, 60, 20, "Particles");
	    Particles->labelsize(12);
	    Particles->textsize(12);
      } // Fl_Value_Input* Particles
      position(X, Y);
      end();
}
