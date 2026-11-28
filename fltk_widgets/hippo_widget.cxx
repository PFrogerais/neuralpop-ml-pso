#include "hippo_widget.h"
void Hippo_Widget::Set_Hippocamp(Hippocamp *h)
{
      hippocamp=h;
      get_model();
}
Hippocamp * Hippo_Widget::Get_Hippocamp(void){
      set_model();
      return hippocamp;
}
void Hippo_Widget::Draw_Input(vector<dcovector > & DB, const double &T )
{

      int res=(int)resolution->value();
      int i;
      int N;
      int Ninit;
      dcovector u(1);
      set_model();
      double Tinit = 0.01;

      switch(Input->value())
            {
            case 0 : // buit
                  hippocamp->Draw_Brownian(T,res,DB);
                  break;
            case 1:  // impulsion
                  N = Fech->value() * T * resolution->value();
                  u(0)=SIG->value();
                  DB.resize(N);
                  Ninit=Fech->value() * Tinit * resolution->value();
                  for (i=0; i<Ninit; i++)
                        {
                              u(0) = SIG->value();
                              DB[i] = u;
                        }
                  for (i=Ninit; i<N; i++)
                        {
                              u(0)=0.;
                              DB[i]= u ;
                              cout<<DB[i-1];
                        }
                  break;
            default :
                  break;
            }
}

void Hippo_Widget::set_model(void) {
      int i;

      hippocamp->SetSeed((int)seed_h->value()); 
      hippocamp->P.C1=C1->value();
      hippocamp->P.C2=C2->value();
      hippocamp->P.C3=C3->value();
      hippocamp->P.C4=C4->value();
      hippocamp->P.C5=C5->value();
      hippocamp->P.C6=C6->value();
      hippocamp->P.C7=C7->value();
  
      hippocamp->P.A=A->value();
      hippocamp->P.B=B->value();
      hippocamp->P.G=G->value();
  
      hippocamp->P.a=a->value();
      hippocamp->P.b=b->value();
      hippocamp->P.g=g->value();
  
      hippocamp->Qv(0,0)=sigv_2->value();
      hippocamp->P.To=To->value();
      hippocamp->P.GPH=GPH->value();
  
      hippocamp->P.MOY=MOY->value();
      hippocamp->P.SIG=SIG->value();

      hippocamp->Ts=1./Fech->value();

      switch (init->value())
            {

            case 0 :
                  
                  hippocamp->Permanent_Init=1;
                  break;

            case 1 :
                  
                  hippocamp->Permanent_Init=0;
                  break;

            case 2 :
                  
                  hippocamp->Permanent_Init=0;
                  hippocamp->R0.identity();
                  hippocamp->R0*=P0->value();
                  break;

            case 3 :
                  
                  hippocamp->Permanent_Init=0;
                  for(i=0; i<hippocamp->X0.l; i++)
                        hippocamp->X0(i)=X0->value();
                  break;

            case 4 :
                  
                  hippocamp->Permanent_Init=0;
                  hippocamp->R0.identity();
                  hippocamp->R0*=P0->value();
                  for(i=0; i<hippocamp->X0.l; i++)
                        hippocamp->X0(i)=X0->value();
                  break;

            default :
                  break;
            }
}

void Hippo_Widget::get_model(void) {
      hippocamp->SetSeed((int)seed_h->value()); 
      C1->value(hippocamp->P.C1);
      C2->value(hippocamp->P.C2);
      C3->value(hippocamp->P.C3);
      C4->value(hippocamp->P.C4);
      C5->value(hippocamp->P.C5);
      C6->value(hippocamp->P.C6);
      C7->value(hippocamp->P.C7);
  
      A->value(hippocamp->P.A);
      B->value(hippocamp->P.B);
      G->value(hippocamp->P.G);
  
      a->value(hippocamp->P.a);
      b->value(hippocamp->P.b);
      g->value(hippocamp->P.g);
  
      sigv_2->value(hippocamp->Qv(0,0));
      To->value(hippocamp->P.To);
      GPH->value(hippocamp->P.GPH);
  
      MOY->value(hippocamp->P.MOY);
      SIG->value(hippocamp->P.SIG);

      Fech->value(1./hippocamp->Ts);

      if (hippocamp->Permanent_Init == 1)
            {
                  init->value(1);
            }
}


Hippo_Widget::Hippo_Widget(int X, int Y, int W, int H, const char *L)
      : Fl_Group(X, Y, W, H, L) {
      hippocamp = new Hippocamp;
      { Fl_Group* o = new Fl_Group(X+0, Y+15, 505, 360);
	    o->box(FL_FLAT_BOX);
	    { Fl_Group* o = new Fl_Group(X+200, Y+210, 120, 80, "output");
		  o->box(FL_DOWN_BOX);
		  o->color(FL_BLACK);
		  { sigv_2 = new Fl_Value_Input(X+270, Y+215, 40, 20, "sigv^2");
			sigv_2->value(0.001);
		  } // Fl_Value_Input* sigv_2
		  { GPH = new Fl_Value_Input(X+270, Y+240, 40, 20, "GPH");
			GPH->value(1.);
		  } // Fl_Value_Input* GPH
		  { To = new Fl_Value_Input(X+270, Y+265, 40, 20, "To");
			To->value(0.32);
		  } // Fl_Value_Input* To
		  o->end();
	    } // Fl_Group* o
    	    { Fl_Group* o = new Fl_Group(X+325, Y+210, 175, 80, "init :");
		  o->box(FL_DOWN_BOX);
		  o->color(FL_BLACK);
                  { init = new Fl_Choice(X+340, Y+215, 150, 20,  "");
                        init->add("X0,P0 to estimated");
                        init->add("X0,P0 known");
                        init->add("P0 to fix");
                        init->add("X0 to fix");
                        init->add("(P0,X0) to fix");
                        init->value(0);
                  }
                  { P0 = new Fl_Value_Input(X+380, Y+240, 55, 20, "P0= I * ");
                        P0->value(1.);
                  } // P0
                  { X0 = new Fl_Value_Input(X+380, Y+265, 55, 20, "X0=  * ");
                        P0->value(1.);
                  } // P0

		  o->end();
	    } // Fl_Group* o

    
	    { Fl_Group* o = new Fl_Group(X+10, Y+210, 185, 80, " Input");
		  o->box(FL_DOWN_BOX);
		  o->color(FL_BLACK);
		  { MOY = new Fl_Value_Input(X+115, Y+220, 65, 25, "MOY");
			MOY->value(90.);
		  } // Fl_Value_Input* MOY
		  { SIG = new Fl_Value_Input(X+115, Y+255, 65, 25, "SIG");
			SIG->value(2.);
		  } // Fl_Value_Input* SIG
                  { Input = new Fl_Choice(X+15, Y+220, 40, 15,  "");
                        Input->add("Brownian");
                        Input->add("impulse");
                        Input->value(0);
                  }

		  o->end();
	    } // Fl_Group* o
    
    
	    { Fl_Group* o = new Fl_Group(X+10, Y+30, 185, 160, "Synaptic Gains");
		  o->box(FL_DOWN_BOX);
		  o->color((Fl_Color)12);
		  { A = new Fl_Value_Input(X+115, Y+46, 65, 28, "Excitation A");
			A->value(10);
		  } // Fl_Value_Input* A
		  { B = new Fl_Value_Input(X+115, Y+82, 65, 28, "Slow Inh. B");
			B->value(10);
		  } // Fl_Value_Input* B
		  { G = new Fl_Value_Input(X+115, Y+122, 65, 26, "Fast Inh. G");
			G->value(10);
		  } // Fl_Value_Input* G
		  o->end();
	    } // Fl_Group* o
    
    
	    { Fl_Group* o = new Fl_Group(X+200, Y+30, 120, 160, "Synaptic dynamics");
		  o->box(FL_DOWN_BOX);
		  o->color((Fl_Color)12);
		  { a = new Fl_Value_Input(X+240, Y+46, 60, 28, "a");
			a->value(100);
		  } // Fl_Value_Input* a
		  { b = new Fl_Value_Input(X+240, Y+82, 60, 28, "b");
			b->value(30);
		  } // Fl_Value_Input* b
		  { g = new Fl_Value_Input(X+240, Y+122, 60, 26, "g");
			g->value(350);
		  } // Fl_Value_Input* g
		  o->end();
	    } // Fl_Group* o
    
    
	    { Fl_Group* o = new Fl_Group(X+325, Y+30, 175, 160, "Connectivity");
		  o->box(FL_DOWN_BOX);
		  o->color((Fl_Color)12);
		  { C1 = new Fl_Value_Input(X+350, Y+50, 60, 25, "C1");
			C1->maximum(300);
			C1->value(135);
		  } // Fl_Value_Input* C1
		  { C2 = new Fl_Value_Input(X+435, Y+50, 60, 25, "C2");
			C2->maximum(300);
			C2->value(108);
		  } // Fl_Value_Input* C2
		  { C3 = new Fl_Value_Input(X+350, Y+85, 60, 25, "C3");
			C3->maximum(300);
			C3->value(33.75);
		  } // Fl_Value_Input* C3
		  { C4 = new Fl_Value_Input(X+435, Y+85, 60, 25, "C4");
			C4->maximum(300);
			C4->value(33.75);
		  } // Fl_Value_Input* C4
		  { C5 = new Fl_Value_Input(X+350, Y+120, 60, 25, "C5");
			C5->maximum(300);
			C5->value(40.5);
		  } // Fl_Value_Input* C5
		  { C6 = new Fl_Value_Input(X+435, Y+120, 60, 25, "C6");
			C6->maximum(300);
			C6->value(13.5);
		  } // Fl_Value_Input* C6
		  { C7 = new Fl_Value_Input(X+395, Y+155, 60, 25, "C7");
			C7->maximum(300);
			C7->value(108);
		  } // Fl_Value_Input* C7

		  o->end();
	    } // Fl_Group* o
    
    
	    { Fl_Group* o = new Fl_Group(X+10, Y+310, 490, 45, "Simulation");
		  o->box(FL_DOWN_BOX);
		  o->color(FL_SELECTION_COLOR);
		  { Fech = new Fl_Value_Input(X+100, Y+320, 60, 25, "Fech");
			Fech->maximum(300);
			Fech->value(256);
		  } // Fl_Value_Input* Fech
		  { resolution = new Fl_Value_Input(X+260, Y+320, 60, 25, "Resolution");
			resolution ->maximum(300);
			resolution ->value(1);
		  } // Fl_Value_Input* resolution
		  { seed_h = new Fl_Value_Input(X+380, Y+320, 60, 25, "seed");
		  } // Fl_Value_Input* seed_h
		  o->end();
	    } // Fl_Group* o
	    o->end();
      } // Fl_Group* o
      end();
}


int Hippo_Widget::Save(ofstream &file)
{
      set_model();
      return hippocamp->Save(file);
}
int Hippo_Widget::Load(ifstream &file)
{
      hippocamp->Load(file);
      get_model();
}
