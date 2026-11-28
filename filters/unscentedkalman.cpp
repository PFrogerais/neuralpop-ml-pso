#include "unscentedkalman.h"

UnscentedKalman::UnscentedKalman(Gaussian_Nonlinear_Model *m)
{

      model=m;
      alpha = 0.5;
      Init();
}

UnscentedKalman::UnscentedKalman(Gaussian_Nonlinear_Model *m, const double & a)
{

      model=m;
      alpha = a;

      Init();



}

void UnscentedKalman::Init(void){
      Gaussian_Nonlinear_Model *m=dynamic_cast<Gaussian_Nonlinear_Model *>(model);
      m->Init();
      X=m->X0;
      Pxx=m->R0;
      cholesky(m->Qw,sqrt_Qw);
      cholesky(m->Qv,sqrt_Qv);
      int Nx=  X.l;
      int Nw= sqrt_Qw.n;
      int N= Nx+Nw;
      int i;
      double lambda = alpha * alpha * N - N;

      w_0  = lambda / (N + lambda);
      w_0c = lambda / (N + lambda) + (3. - alpha * alpha );
      w    = 1. /(2.*(N+ lambda));

      sX.resize(2*N+1);
      sW.resize(2*N+1);
      sY.resize(2*N+1);

      Likelihood = 0.;
}

int UnscentedKalman::FilterUpdate(const vector<double> &Y)
{
      return FilterUpdate(std_to_lapack(Y));
}

int UnscentedKalman::FilterUpdate(const dcovector &Y)
{
      
      Gaussian_Nonlinear_Model *m=dynamic_cast<Gaussian_Nonlinear_Model *>(model);
      int N,i;
      dgematrix cxx,cyy,cxy,k;
      dcovector my,mx;
      dcovector I;

      SP_Init();
      N=sX.size();

      for(i=0;i<N;i++)
	    {
		  sX[i]=m->State_Function(sX[i],sW[i]);
	    }

      U_Mean(sX,mx);
      Xp=lapack_to_std(mx);

      U_Cov(sX,mx,sX,mx,cxx);

      for(i=0;i<N;i++)
	    {
		  sY[i]=m->Observation_Function(sX[i]);
	    }

      U_Mean(sY,my);
      U_Cov(sY,my,sY,my,cyy);

      cyy=cyy + m->Qv;

      U_Cov(sX,mx,sY,my,cxy);

      k=cxy*CPPL::i(cyy);

      I = (Y-my);
      X = mx + k * I;

      Pxx = cxx - k * cyy * t(k);


      Likelihood += -0.5* I.l * log(_2_PI_) - 0.5*log(det(cyy)) - 0.5 * CPPL::t(I) * CPPL::i(cyy) * I;

      return 0;
}

void UnscentedKalman::SP_Init(void)
{
      int Nx=  X.l;
      int Nw= sqrt_Qw.n;
      int N= Nx+Nw;
      int i;
      dgematrix  sqrt_Pxx;
      double phi = alpha*sqrt(N);

      cholesky(Pxx,sqrt_Pxx);
      sX[0]=X;
      sW[0].zero();

      for(i=1;i<1+Nx;i++){
	    sX[i]=X + phi*get_column(sqrt_Pxx,i-1);
	    sW[i].zero();
      }
      for(i=Nx+1;i<1+Nx+Nw;i++){
	    sX[i]=X;
	    sW[i]=phi*get_column(sqrt_Qw,i-(Nx+1));
      }
      for(i=1+Nx+Nw;i<1+2*Nx+Nw;i++){
	    sX[i]=X-phi*get_column(sqrt_Pxx,i-(1+Nx+Nw));
	    sW[i].zero();
      }
      for(i=1+2*Nx+Nw;i<1+2*Nx+2*Nw;i++){
	    sX[i]=X;
	    sW[i]=-phi*get_column(sqrt_Qw,i-(1+2*Nx+Nw));
      }
}

int UnscentedKalman::U_Mean(const vector<dcovector> &sP, 
			    dcovector & mean)
{
      int N=sP[0].l;
      int i;
      mean.resize(N);
      mean=sP[0]*w_0;
      N=sP.size();
      for (i=1;i<N;i++)
	    mean +=w * (sP[i]);
}

int UnscentedKalman::U_Cov(const vector<dcovector> &sP1, 
			   const dcovector &m1,
			   const vector<dcovector> &sP2, 
			   const dcovector &m2,
			   dgematrix & cov)
{
      int N=sP1[0].l;
      int M=sP2[0].l;
      int i;
      cov.resize(N,M);
      cov.zero();
      N=sP1.size();
      drovector Xt = CPPL::t(sP2[0] - m2);
      dcovector X = (sP1[0] - m1);
      cov =  X* Xt;
      cov*=w_0c;
      for(i=1;i<N;i++)
	    cov += w * ((sP1[i] - m1) * CPPL::t(sP2[i] - m2));
}

dcovector get_column(const dgematrix &M, const int & k)
{
      dcovector X;
      int i;
      X.resize(M.m);
      for (i=0;i<M.m;i++)
	    X(i)=M(i,k);
      return X;
}



vector<double> UnscentedKalman::ExpectedGet(void)
{
      return lapack_to_std(X);
}


double UnscentedKalman::LikelihoodGet(void)
{
      return Likelihood;
}


void UnscentedKalman::SetSeed(const int & s)
{
}


int UnscentedKalman::Save(ofstream &file)
{
      file<<alpha<<endl ;

      model->Save(file);

      return 0;
}
int UnscentedKalman::Load(ifstream &file)
{
      file>>alpha;

      model->Load(file);

      return 0;
}
