#include "hippocamp_model.h"
#ifdef __MPI_USED
MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const H_Param &P){
      mpi_message << P.A
                  << P.B 
                  << P.G 
                  << P.C1  
                  << P.C2  
                  << P.C3  
                  << P.C4  
                  << P.C5  
                  << P.C6  
                  << P.C7  
                  << P.g  
                  << P.a  
                  << P.b  
                  << P.v0  
                  << P.e0  
                  << P.r   
                  << P.To   
                  << P.GPH  
                  << P.MOY  
                  << P.SIG  
                  <<  P.Fech  
                  << P.Fsim ;
      return mpi_message;
}

void operator >>(MPI_MESSAGE& mpi_message, H_Param & P ){
      mpi_message >> P.A;
      mpi_message >> P.B ;
      mpi_message >> P.G ;
      mpi_message >> P.C1  ;
      mpi_message >> P.C2  ;
      mpi_message >> P.C3  ;
      mpi_message >> P.C4  ;
      mpi_message >> P.C5  ;
      mpi_message >> P.C6  ;
      mpi_message >> P.C7  ;
      mpi_message >> P.g  ;
      mpi_message >> P.a  ;
      mpi_message >> P.b  ;
      mpi_message >> P.v0  ;
      mpi_message >> P.e0  ;
      mpi_message >> P.r   ;
      mpi_message >> P.To   ;
      mpi_message >> P.GPH  ;
      mpi_message >> P.MOY  ;
      mpi_message >> P.SIG  ;
      mpi_message >>  P.Fech ; 
      mpi_message >> P.Fsim ;
}

#endif

ostream& operator <<(ostream &s, const H_Param &P){
      s << P.A   <<endl; 
      s  << P.B  <<endl; 
      s  << P.G  <<endl; 
      s  << P.C1 <<endl; 
      s  << P.C2 <<endl; 
      s  << P.C3 <<endl; 
      s  << P.C4 <<endl; 
      s  << P.C5 <<endl; 
      s  << P.C6 <<endl; 
      s  << P.C7 <<endl; 
      s  << P.g  <<endl; 
      s  << P.a  <<endl; 
      s  << P.b  <<endl; 
      s  << P.v0 <<endl; 
      s  << P.e0 <<endl; 
      s  << P.r  <<endl; 
      s  << P.To <<endl; 
      s  << P.GPH<<endl; 
      s  << P.MOY      <<endl; 
      s  << P.SIG      <<endl; 
      s  <<  P.Fech    <<endl; 
      s  << P.Fsim     <<endl;
      return s;
}

void operator >>(istream& s, H_Param & P ){
      s >> P.A;
      s >> P.B ;
      s >> P.G ;
      s >> P.C1  ;
      s >> P.C2  ;
      s >> P.C3  ;
      s >> P.C4  ;
      s >> P.C5  ;
      s >> P.C6  ;
      s >> P.C7  ;
      s >> P.g  ;
      s >> P.a  ;
      s >> P.b  ;
      s >> P.v0  ;
      s >> P.e0  ;
      s >> P.r   ;
      s >> P.To   ;
      s >> P.GPH  ;
      s >> P.MOY  ;
      s >> P.SIG  ;
      s >>  P.Fech ; 
      s >> P.Fsim ;
}



Hippocamp::Hippocamp(void):Continuous_Discrete_Model(){

      P.A = 5.; 
      P.B = 20.;
      P.G = 50.;

      // Connectivity constants
      P.C1 = 135. ; // C_P_pP
      P.C2 = 108. ;// C_PP_p
      P.C3 = 33.75;// C_ISP
      P.C4 = 33.75;   // C_PIS
      P.C5 = 40.5;   // C_IfP
      P.C6 = 13.5 ;  // C_IfIs
      P.C7 = 108.;  // C_PIf

      // cstes de tps synaptiques
      P.g = 350.0 ;
      P.a = 100.0 ;
      P.b = 30. ;

      // param. sigmoide
      P.v0 = 6.0 ;
      P.e0 =  2.5 ;
      P.r  =  0.56 ;

      // param of the high pass filter
      P.To  =  0.32  ; //time constant
      P.GPH = 1.0 ;        // Gain
      //  System noise
      P.MOY =	90.0 ;
      P.SIG =	2.0 ;

      // smpling frequency

      P. Fech =256. ;

      //discretisation frequency
      P.Fsim = 256.;
  
      G.resize(11,1);
      G.zero();
      G(6,0)=P.A*P.a*P.SIG;



      Q.resize(1);
      Q(0,0)= 1.;
      Qv.resize(1);
      Qv(0,0)=0.001;
  
      X0.resize(11);
      X0.zero();
      R0.resize(11);
      R0.identity();
      R0*=1;
      Ts=1/256.;

      Permanent_Init=1;
}

dgematrix Hippocamp::Diffusion_Function(const dcovector & X)
{
      G(6,0)=P.A*P.a*P.SIG;
      return G;	
}

double Hippocamp::sigm(const double & u) 
{
      return (2*P.e0/(1+exp(P.r*(P.v0-u))));
}

double Hippocamp::dsigm_du(const double & u)
{
      return P.e0*P.r/(1+cosh(P.r*(P.v0-u)));

}
dcovector Hippocamp::Observation_Function(const dcovector& X)
{
      dcovector Y(1);
      Y(0)=X(10);

      return Y;
}
dgematrix J_Observation_Function(const dcovector & X)
{
      dgematrix H(1,11);
      H.zero();
      H(0,10)=1.;

      return H;
}

dcovector Hippocamp::Drift_Function(const dcovector & X)
{
      dcovector dX(X.l);
      double  Aa  = P.A * P.a;
      double  a_2 = 2 * P.a; 
      double  aa  = P.a * P.a ;

      double  Bb  = P.B * P.b;
      double  b_2 = 2 * P.b; 
      double bb = P.b*P.b ;


      dX(0)  = X(5);
  
      dX(5)  = Aa * sigm(X(1)-X(2)-X(3)) - a_2 * X(5) - aa * X(0);
  
      dX(1)  = X(6);
  
      dX(6)  = Aa * ((P.MOY)+ P.C2 * sigm(P.C1* X(0))) - a_2 * X(6) - aa * X(1);
  
      dX(2)  = X(7);
  
      dX(7)  = Bb * (P.C4 * sigm(P.C3 * X(0)) ) - b_2 * X(7) - bb * X(2);
  
      dX(3)  = X(8);
  
      dX(8)  = P.G * P.g * (P.C7 * sigm(P.C5 * X(0) - P.C6 * X(4)) ) - 2 * P.g * X(8) - P.g*P.g * X(3);
  
      dX(4)  = X(9);
  
      dX(9)  = Bb * (sigm(P.C3 * X(0)) ) - b_2 * X(9) - bb * X(4);
  
      dX(10) = (-1./P.To) * X(10) + P.GPH * (X(6) - X(7) - X(8));

      return dX;
}

dgematrix Hippocamp::J_Drift_Function(const dcovector & X){
      dgematrix J(11,11);
      J.zero();
      int i;
      for(i=0;i<5;i++)
            J(i,i+5)=1.;

      J(5,0)= - P.a * P.a;
      J(6,1)= - P.a * P.a;
      J(7,2)= - P.b * P.b;
      J(8,3)= - P.g * P.g;
      J(9,4)= - P.b * P.b;

      J(5,5)= - 2. * P.a;
      J(6,6)= - 2. * P.a;
      J(7,7)= - 2. * P.b;
      J(8,8)= - 2. * P.g;
      J(9,9)= - 2. * P.b;

      J(5,1)=  P.A * P.a * dsigm_du(X(1)-X(2)-X(3));
      J(5,2)= -P.A * P.a * dsigm_du(X(1)-X(2)-X(3));
      J(5,3)= -P.A * P.a * dsigm_du(X(1)-X(2)-X(3));

      J(6,0)=  P.C1 * P.C2 * P.A * P.a * dsigm_du(P.C1 * X(0));

      J(7,0)=  P.C3 * P.C4 * P.B * P.b * dsigm_du(P.C3 * X(0));

      J(8,0)=  P.C5 * P.C7 * P.G * P.g * dsigm_du(P.C5 * X(0) - P.C6 * X(4));
      J(8,4)= -P.C6 * P.C7 * P.G * P.g * dsigm_du(P.C5 * X(0) - P.C6 * X(4));

      J(9,0)= P.C3 * P.B * P.b * dsigm_du(P.C3 * X(0));

      J(10,6)=  P.GPH;
      J(10,7)= -P.GPH;
      J(10,8)= -P.GPH;
      J(10,10)= -1./P.To;
      return J;
}


int Hippocamp::Save(ofstream & file){
  
      Continuous_Discrete_Model::Save(file);
  
      file<<P;
  
      return 0;
}

int Hippocamp::Load(ifstream & file){

      Continuous_Discrete_Model::Load(file);

      file>>P;

      return 0;
}

void Hippocamp::Init(void)
{
      vector<vector<double> > Y;
      vector<vector<double> > X;
      int N_B=512;
      dcovector Z;
      int Ninit=512;
      dsymatrix qw;
      dsymatrix r0;
      double ts =Ts;
      Ts=1./256.;
      Heun_CD_Model heun(this,1);
      heun.SetSeed(0);
      if (Permanent_Init)
            {
                  heun.Init_Draw_Mode=__GAUSSIAN;
                  heun.X0.zero();
                  heun.R0.zero();
                  heun.Gaussian_Nonlinear_Model::Simulate(N_B,X,Y); 
                  heun.X0=std_to_lapack(X[X.size()-1]);
                  heun.Gaussian_Nonlinear_Model::Simulate(Ninit,X,Y);
                  X0=mean(X);
                  R0=cov(X);
            }
      Ts=ts;
} 
#ifdef __MPI_USED

void   Hippocamp::mpi_write_msg(MPI_MESSAGE & msg)
{
      Continuous_Discrete_Model::mpi_write_msg(msg);
      msg<<P;
}
void   Hippocamp::mpi_read_msg(MPI_MESSAGE & msg)
{
      Continuous_Discrete_Model::mpi_read_msg(msg);
      msg>>P;

}
#endif
