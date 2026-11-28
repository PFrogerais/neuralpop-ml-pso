#include "gaussian_nonlinear_model.h"


Gaussian_Nonlinear_Model::Gaussian_Nonlinear_Model(void):Markovian_Model<double,long double>::Markovian_Model()
{
      Init_Draw_Mode = __GAUSSIAN;
      cmpt=0;
}

vector<double> Gaussian_Nonlinear_Model::DrawInit(void)
{
      vector<double> X;
      dcovector Z;
      int N=Init_Cloud.size();
      switch(Init_Draw_Mode)
	    {
	    case __GAUSSIAN :
		  multivariate_normal_draw(Z,this->r,R0);
		  Z+=X0;
		  X=lapack_to_std(Z);
		  break;
	    default :
		  if(N==0)
			Get_From_Simulation();
		  if(cmpt>N-1)
			cmpt=0;

		  X=Init_Cloud[cmpt++];
		  break;
	    }
      return X;
}

void Gaussian_Nonlinear_Model::Get_From_Simulation(void)
{
      int Ninit=200;
      vector<vector<double> > X;
      vector<vector<double> > Y;

      switch(Init_Draw_Mode)
            {
            case __NOISY     :

                  Init_Draw_Mode = __GAUSSIAN;
                  Simulate(Ninit,Init_Cloud,Y);
                  Init_Draw_Mode = __NOISY;
                  break;

            case __NOISELESS :

                  Init_Draw_Mode = __GAUSSIAN;
                  Simulate(Ninit,Init_Cloud,Y);
                  Init_Draw_Mode = __NOISELESS;
                  break;

            default :

                  break;
            }
                        
}
void Gaussian_Nonlinear_Model::Init(void)
{

}

vector<double> Gaussian_Nonlinear_Model::DrawTransition(const vector<double> & Xkm1)
{
      dcovector X=std_to_lapack(Xkm1);
      dcovector W;

      multivariate_normal_draw(W,r,Qw);
      X=State_Function(X,W);

      return lapack_to_std(X);
}

long double Gaussian_Nonlinear_Model::ObservationDensity(const vector<double> & Y,const vector<double> & X)
{
      return multivariate_normal_evaluate(std_to_lapack(Y)-(Observation_Function(std_to_lapack(X))),Qv);
}

vector<double> Gaussian_Nonlinear_Model::DrawObservation(const vector<double> & X)
{
      dcovector V;
      multivariate_normal_draw(V,r,Qv);
      dcovector Y=Observation_Function(std_to_lapack(X))+V;
      return lapack_to_std(Y);
}


int  Gaussian_Nonlinear_Model::Save(ofstream & file)
{
      file<<Init_Draw_Mode<<endl;
      save_dsymatrix(Qw,file);
      save_dsymatrix(Qv,file);
      save_dsymatrix(R0,file);
      save_dcovector(X0,file);
      return 0;
}

int  Gaussian_Nonlinear_Model::Load(ifstream & file)
{
      file>>Init_Draw_Mode;
      load_dsymatrix(Qw,file);
      load_dsymatrix(Qv,file);
      load_dsymatrix(R0,file);
      load_dcovector(X0,file);
      return 0;
}

#ifdef __MPI_USED
void   Gaussian_Nonlinear_Model::mpi_write_msg(MPI_MESSAGE & msg)
{
      msg<<Init_Draw_Mode;
      msg<<Qw;
      msg<<Qv;
      msg<<R0;
      msg<<X0;
}
void  Gaussian_Nonlinear_Model::mpi_read_msg(MPI_MESSAGE & msg)
{
      msg>>Init_Draw_Mode;
      msg>>Qw;
      msg>>Qv;
      msg>>R0;
      msg>>X0;
}
#endif
dgematrix Gaussian_Nonlinear_Model::Jx_State_Function(const dcovector & X,const dcovector&  W)
{
      GNM_METHOD_2P p=&Gaussian_Nonlinear_Model::State_Function;
      return numerical_jacobian_p1(this,p,X,W);
}

dgematrix Gaussian_Nonlinear_Model::Jw_State_Function(const dcovector & X,const dcovector&  W)
{
      GNM_METHOD_2P p=&Gaussian_Nonlinear_Model::State_Function;
      return numerical_jacobian_p2(this,p,X,W);
}


dgematrix Gaussian_Nonlinear_Model::J_Observation_Function(const dcovector & X)
{
      GNM_METHOD p=&Gaussian_Nonlinear_Model::Observation_Function;
      return numerical_jacobian(this,p,X);
}


vector<double> Gaussian_Nonlinear_Model::DrawOptimal(const vector<double> & Yk,
                                                     const vector<double> & Xkm1)
{
      dcovector X=std_to_lapack(Xkm1);

      dcovector Y=std_to_lapack(Yk);

      dcovector W(Qw.n);
      W.zero();

      dgematrix G=Jw_State_Function(X,W);

      dgematrix H=J_Observation_Function(X);
      
      dgematrix M = Qw * (t(G) * t(H)) * i(H*G*(Qw*t(H*G)) + Qv) ;

      dgematrix Q = Qw - M * H * G * Qw;

      dcovector V;

      dcovector mx=State_Function(X,W) + G * M * (Y - H * State_Function(X,W));

      multivariate_normal_draw(V,r,Q);  

      vector<double> Xs= lapack_to_std(mx + G * V);

      return Xs;
}

void Gaussian_Nonlinear_Model::Get_Linear_Parameters(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &G, dcovector &Xp)
{
      Xp = State_Function(X,W);
      G  = Jw_State_Function(X,W);
      F  = Jx_State_Function(X,W);
}

long double Gaussian_Nonlinear_Model::ObsOptimalDensity(const vector<double> & Yk, const vector<double> &Xkm1)
{

      dcovector X=std_to_lapack(Xkm1);

      dgematrix H=J_Observation_Function(X);

      dcovector W(Qw.n);
      W.zero();

      dcovector my = H * State_Function(X,W);

      dgematrix G=Jw_State_Function(X,W);

      dgematrix Q = H * G * (Qw * t(H * G)) + Qv;
      return multivariate_normal_evaluate(std_to_lapack(Yk)-my,Q);
}
