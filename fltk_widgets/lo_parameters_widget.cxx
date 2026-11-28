#include "lo_parameters_widget.h"

string LO_Parameters_Widget::Unknown_Param_Get(void)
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

vector<int> LO_Parameters_Widget::Get_Selected(void)
{
      int i;
      vector<int> V;
      int N=Param_Browser->nitems();
      for (i=1; i<=N; i++)
	    if(Param_Browser->checked(i))
		  V.push_back(i-1);
      return V;
}


vector<double> LO_Parameters_Widget::Get_Init(void)
{
      int i;
      int N=Param_Browser->nitems();

      vector<double> X;
      for (i=1; i<=N; i++)
	    {
		  if(Param_Browser->checked(i))
			{
			      X.push_back(X0[i-1]);
			}
	    }

      return X;
}


void LO_Parameters_Widget::Set_LO_Parameters(const vector<double> &X,const vector<int> &V )
{
      int i;
      int N;

      N=V.size();
      Param_Browser->check_none();
      for (i=0; i< N; i++)
	    {
		  Param_Browser->set_checked(V[i]+1);
		  X0[V[i]] = X[i];
	    }
}

void LO_Parameters_Widget::Add(const char * name, const double &x)
{
      Param_Browser->add(name);
      X0.push_back(x);
}

void LO_Parameters_Widget::cb__i(Fl_Check_Browser*, void*) 
{
      int i=Param_Browser->value();
      if(i>0 && i<=X0.size())
	    {
		  Xinit->value(X0[i-1]);
	    }
}

void LO_Parameters_Widget::cb_(Fl_Check_Browser* o, void* v) 
{
      ((LO_Parameters_Widget*)(o->parent()))->cb__i(o,v);
}

void LO_Parameters_Widget::cb_Xinit_i(Fl_Value_Input*, void*) 
{
      int i=Param_Browser->value();
      if(i>0 && i<=X0.size())
	    X0[i-1]=Xinit->value();
}

void LO_Parameters_Widget::cb_Xinit(Fl_Value_Input* o, void* v) 
{
      ((LO_Parameters_Widget*)(o->parent()))->cb_Xinit_i(o,v);
}


LO_Parameters_Widget::LO_Parameters_Widget(int X, int Y, int W, int H, const char *L)
  : Fl_Group(0, 0, W, H, L) 
{
      { Param_Browser = new Fl_Check_Browser(25, 15, 135, 145);
	    Param_Browser->type(3);
	    Param_Browser->labelsize(12);
	    Param_Browser->textsize(12);
	    Param_Browser->callback((Fl_Callback*)cb_);
	    Param_Browser->when(FL_WHEN_RELEASE);
      } // Fl_Check_Browser* o

      { Xinit = new Fl_Value_Input(75, 165, 85, 20, "Init");
	    Xinit->labelsize(12);
	    Xinit->textsize(12);
	    Xinit->callback((Fl_Callback*)cb_Xinit);
      } // Fl_Value_Input* Min

      position(X, Y);
      end();
}
