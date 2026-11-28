#include "continuous_discrete_model.h"
dcovector copy(const dcovector & X, const int & n){
      int i,N=n*X.l;
      dcovector Y(N);
      for (i=0;i<N;i++)
	    Y(i)=X(i%X.l);
      return Y;
}

dsymatrix copy(const dsymatrix & X, const int & a){
      int i,j,k,N=a*X.n;
      dsymatrix Y(N);
      Y.zero();
      for (k=0;k<a;k++)
	    for (j=k*X.n;j<X.n*(k+1);j++){
		  for (i=k*X.n;i<X.n*(k+1);i++)
			Y(i,j)=X(i%X.n,j%X.n);
	    }
      return Y;
}

dgematrix copy(const dgematrix & X, const int & a){
      int i,j,k,N=a*X.n,M=a*X.m;
      dgematrix Y(M,N);
      Y.zero();
      for (k=0;k<a;k++)
	    for (j=k*X.n;j<X.n*(k+1);j++){
		  for (i=k*X.m;i<X.m*(k+1);i++)
			Y(i,j)=X(i%X.m,j%X.n);
	    }
      return Y;
}

int cut(vector<dcovector> & U,const dcovector & X, const int & n){
      int i,j,N=X.l;
      int k=N/n;
      U.resize(n);
      if(!(N%n)){
	    for(j=0;j<n;j++){
		  U[j].resize(k);
		  for(i=0;i<k;i++)
			U[j](i)=X(i+j*k);
	    }    
	    return 0;
      }
      else {
	    cout<< "pb to cut N%n != 0"<<endl;
	    return 1;
      }
}
dcovector paste(const vector<dcovector> & U){
      int j,i,k;
      int n=U.size();
      int l;
      dcovector X;
      if (n!=0){
	    l=U[0].l;
	    X.resize(l*n);
	    k=0;
	    for(i=0;i<n;i++){
		  for(j=0;j<l;j++){
			X(k)=U[i](j);
			k++;
		  }
	    }
      }
      return X;
}

dgematrix paste(const vector<dgematrix> & G){
      int a=G.size();
      dgematrix Y;
      int i,j,k,N,M;
      if(a>0){
	    N=G[0].n;
	    M=G[0].m;
	    Y.resize(a*M,a*N);
	    Y.zero();
	    for (k=0;k<a;k++)
		  for (j=k*M;j<M*(k+1);j++){
			for (i=k*N;i<N*(k+1);i++){
			      Y(j,i)=G[k](j%M,i%N);

			}
		  }
      }
      return Y;
}


Continuous_Discrete_Model:: Continuous_Discrete_Model(void){
      gsl_rng_env_setup(); 
      r = gsl_rng_alloc (gsl_rng_taus);
      gsl_rng_set(r,time(0)); 
}

Continuous_Discrete_Model:: ~Continuous_Discrete_Model(void){
      gsl_rng_free(r); 
}

dgematrix Continuous_Discrete_Model::J_Drift_Function(const dcovector & X){
      f_cd_m p=&Continuous_Discrete_Model::Drift_Function;
      return numerical_jacobian(this,p,X);
}

dgematrix Continuous_Discrete_Model::J_Observation_Function(const dcovector & X){
      f_cd_m p=&Continuous_Discrete_Model::Observation_Function;
      return numerical_jacobian(this,p,X);
}


void Continuous_Discrete_Model::Draw_Brownian(const double &T, const int &res, vector<dcovector> & DB){
      dcovector W;
      double Te=Ts /(double)res;
      dsymatrix Qw = Q * Te;
      int N_db = (int)(T/Te) + (int)(Ts/Te);
      int i;
      DB.resize(N_db);

      for (i = 0 ; i < N_db ; i++)
	    {
		  multivariate_normal_draw(W,r,Qw);
	      
		  DB[i]=W;
	    }
}



void Continuous_Discrete_Model::SetSeed(const int & s){
      gsl_rng_set(r,s); 
}

int Continuous_Discrete_Model::Save(ofstream & s){
      save_dgematrix(G,s);
      save_dsymatrix(Q,s);
      save_dsymatrix(Qv,s);
      s<<Ts<<endl;
      s<<D<<endl;
      save_dcovector(X0,s);
      save_dsymatrix(R0,s);
      return 0;
}

int Continuous_Discrete_Model::Load(ifstream & s){
      load_dgematrix(G,s);
      load_dsymatrix(Q,s);
      load_dsymatrix(Qv,s);
      s>>Ts;
      s>>D;
      load_dcovector(X0,s);
      load_dsymatrix(R0,s);
      return 0;
}

#ifdef __MPI_USED
void   Continuous_Discrete_Model::mpi_write_msg(MPI_MESSAGE & msg)
{
      msg<<G;
      msg<<Q;
      msg<<Qv;
      msg<<Ts;
      msg<<D;
      msg<<X0;
      msg<<R0;
}
 void   Continuous_Discrete_Model::mpi_read_msg(MPI_MESSAGE & msg)
{
      msg>>G;
      msg>>Q;
      msg>>Qv;
      msg>>Ts;
      msg>>D;
      msg>>X0;
      msg>>R0;
}
#endif

//  -----------------------------               Discrete_Approximation_CD_Model


Discrete_Approximation_CD_Model::Discrete_Approximation_CD_Model(void): Gaussian_Nonlinear_Model(){
      cd_model=NULL;
      alpha=0;
}
Discrete_Approximation_CD_Model::Discrete_Approximation_CD_Model(Continuous_Discrete_Model *m)
{
      alpha=1;
      cd_model=m;
      X0=cd_model->X0;
      R0=cd_model->R0;
      Qw=cd_model->Q * cd_model->Ts;
      Qv=cd_model->Qv;
}
Discrete_Approximation_CD_Model::Discrete_Approximation_CD_Model(Continuous_Discrete_Model *m,const int &a)
{
      double T;
      dsymatrix Q;
  
      alpha=a;
      cd_model=m;
      Q=cd_model->Q;
      T= cd_model->Ts/((double)alpha);

      X0=cd_model->X0;
      R0=cd_model->R0;

      Q*=T;
      Qw=copy(Q,alpha);
      Qv=cd_model->Qv;

}

void Discrete_Approximation_CD_Model::Set_Alpha(const int & a)
{
      double T;
      dsymatrix Q;
  
      alpha=a;
      Q=cd_model->Q;

      T= cd_model->Ts/((double)alpha);

      Q*=T;

      Qw=copy(Q,alpha);
}

int Discrete_Approximation_CD_Model::Get_Alpha(void)
{
      return alpha;
}

void Discrete_Approximation_CD_Model::Get_Linear_Parameters(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp){
      int i;
      vector<dcovector> Xk(alpha+1);
      vector<dcovector> Uw;
      vector<dgematrix> Jx(alpha);
      vector<dgematrix> Jw(alpha);
      vector<dgematrix> L(alpha);
      vector<dgematrix> G(alpha);


      cut(Uw,W,alpha);
      Xk[0]=X;
      F.resize(X.l,X.l);
      F.identity();

      for(i=0;i<alpha;i++)
            {
                  Get_Linear_Scheme(Xk[i],Uw[i],Jx[i],Jw[i],Xk[i+1]);
                  F*=Jx[i];
            }
      Xp= Xk[alpha];

      

      L[0].resize(X.l,X.l);
      L[0].identity();

      for(i=1; i<alpha; i++)
            L[i] =  L[i-1] * Jx[alpha - i];

      for(i=0; i<alpha; i++)
            G[i] =  L[alpha-i-1] * Jw[i];

      J=cat(G); 
}

void Discrete_Approximation_CD_Model::Init(void){
      cd_model->Init();
      X0=cd_model->X0;
      R0=cd_model->R0;
}
dcovector Discrete_Approximation_CD_Model::State_Function(const dcovector & X,const dcovector&  W)
{
      int i;
      dcovector Xk;
      vector<dcovector> Uw;

      cut(Uw,W,alpha);

      Xk=X;
      for(i=0;i<alpha;i++)
	    Xk=Scheme(Xk,Uw[i]);

      return Xk;
}

dgematrix Discrete_Approximation_CD_Model::Jx_State_Function(const dcovector & X,const dcovector&  W)
{
      int i;
      vector<dcovector> Xk(alpha);
      vector<dcovector> Uw;
      dgematrix J(X.l,X.l);
      cut(Uw,W,alpha);
      
      Xk[0]=X;
      for(i=1;i<alpha;i++)
            Xk[i]=Scheme(Xk[i-1],Uw[i-1]);
      
      J.identity();
      
      for(i=0; i<alpha; i++)
            J *= Jx_Scheme(Xk[i],Uw[i]); 

      return J;
}

dgematrix Discrete_Approximation_CD_Model::Jw_State_Function(const dcovector & X,const dcovector&  W)
{
      dgematrix J(X.l,W.l);
      int i;
      vector<dcovector> Xk(alpha);
      vector<dcovector> Uw;
      vector<dgematrix> Jx(alpha);
      vector<dgematrix> Jw(alpha);
      vector<dgematrix> L(alpha);
      vector<dgematrix> G(alpha);


      cut(Uw,W,alpha);
      
      Xk[0]=X;
      for(i=1;i<alpha;i++)
            Xk[i]=Scheme(Xk[i-1],Uw[i-1]);
      
      for(i=0; i<alpha; i++)
            Jx[i] = Jx_Scheme(Xk[i],Uw[i]); 
      
      for(i=0; i<alpha; i++)
            Jw[i] = Jw_Scheme(Xk[i],Uw[i]); 

      L[0].resize(X.l,X.l);
      L[0].identity();

      for(i=1; i<alpha; i++)
            L[i] =  L[i-1] * Jx[alpha - i];

      for(i=0; i<alpha; i++)
            G[i] =  L[alpha-i-1] * Jw[i];

      J=cat(G); 
      
      return J;

            
}

void Discrete_Approximation_CD_Model::Simulate(const vector<dcovector> & DB, const int &a_b , vector<vector<double> > & X, vector<vector<double> > &Y)
{
      int i,j;
      int N_db=DB.size();
      //      int a_b =(int)(cd_model->Ts/T * (double)(N_db) );
      int r = (int)(a_b/alpha );
      vector<dcovector> DBp;  
      int N_dbp;
      int N_w;
      int N_wi ;
      vector<dcovector> W;

      if( r > 0 )
	    {
		  N_dbp = N_db / r;
		  DBp.resize(N_dbp);
      
		  for (i=0; i<N_dbp; i++)
			{
			      DBp[i].resize(DB[0].l);
			      DBp[i].zero();
			      for( j=r*i ; j< r*i + r ; j++) 
				    {
					  DBp[i]+=DB[j];
				    }
			}

		  N_w =  N_dbp / alpha;
		  W.resize(N_w);
		  for (i=0; i<N_w ; i++)
			{
			      N_wi = DBp[i].l * alpha;
			      W[i].resize(N_wi);
			      for (j=0; j<N_wi ; j++)
				    {
					  W[i](j) = DBp[alpha * i + (int)(j/DBp[i].l)](j% DBp[i].l) ;
				    }
			}

		  X.resize(N_w);
		  Y.resize(N_w);
		  X[0]=DrawInit();
		  Y[0]=DrawObservation(X[0]);
		  
		  for (int i=1;i<N_w;i++){
			X[i] = lapack_to_std(State_Function(std_to_lapack(X[i-1]),W[i]));
			Y[i] = DrawObservation(X[i]);
		  }

	    }
      else
	    cout<<"-- resolution brownian Problem !"<<endl;
}
  
dcovector Discrete_Approximation_CD_Model::Observation_Function(const dcovector &X)
{
      return cd_model->Observation_Function(X);
}

dgematrix Discrete_Approximation_CD_Model::J_Observation_Function(const dcovector& X)
{
      return cd_model->J_Observation_Function(X);
}


int Discrete_Approximation_CD_Model::_load(ifstream & file)
{
      double T;
      dsymatrix Q;

      file>>alpha;
  
      cd_model->Load(file);
      Q=cd_model->Q;
      T= cd_model->Ts/((double)alpha);
      X0=cd_model->X0;
      R0=cd_model->R0;
      Q*=T;
      Qw=copy(Q,alpha);
      Qv=cd_model->Qv;

      return 0;
}

int Discrete_Approximation_CD_Model::_save(ofstream & file)
{
      file<<alpha<<endl;
  
      cd_model->Save(file);
      
      return 0;
}


int Discrete_Approximation_CD_Model::Save(ofstream & file)
{

      Gaussian_Nonlinear_Model::Save(file);  
      _save(file);

      return 0;
}

int Discrete_Approximation_CD_Model::Load(ifstream & file)
{

      Gaussian_Nonlinear_Model::Load(file);    
  
      _load(file);
      return 0;
}

#ifdef __MPI_USED

void    Discrete_Approximation_CD_Model::mpi_write_msg(MPI_MESSAGE & msg)
{
      Gaussian_Nonlinear_Model::mpi_write_msg(msg);  

      msg<<alpha;
  
      cd_model->mpi_write_msg(msg);
}

void    Discrete_Approximation_CD_Model::mpi_read_msg(MPI_MESSAGE & msg)
{
      double T;
      dsymatrix Q;

      Gaussian_Nonlinear_Model::mpi_read_msg(msg);  

      
      msg>>alpha;
  
      cd_model->mpi_read_msg(msg);
      Q  = cd_model->Q;
      T  = cd_model->Ts/((double)alpha);
      X0 = cd_model->X0;
      R0 = cd_model->R0;
      Q *= T;
      Qw = copy(Q,alpha);
      Qv = cd_model->Qv;
}
#endif

//   ------------------------          EULER  

Euler_CD_Model::Euler_CD_Model(void)
{

}
Euler_CD_Model::Euler_CD_Model(Continuous_Discrete_Model *m, const int & a):
      Discrete_Approximation_CD_Model(m,a)
{
}

dcovector Euler_CD_Model::Scheme(const dcovector & X,const dcovector & W)
{
      double delta = cd_model->Ts /( (double) alpha );
      return (X + delta*cd_model->Drift_Function(X) + cd_model->Diffusion_Function(X)*W);
}

dgematrix Euler_CD_Model::Jx_Scheme(const dcovector &X, const dcovector &W)
{
      dgematrix L(X.l,X.l);

      L.identity();

      return 	(L + cd_model->Ts/( (double) alpha ) * cd_model->J_Drift_Function(X));

}

dgematrix Euler_CD_Model::Jw_Scheme(const dcovector &X, const dcovector &W)
{
      return cd_model->Diffusion_Function(X);
}

void Euler_CD_Model::Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp)
{
      double delta = cd_model->Ts /( (double) alpha );

      dgematrix L(X.l,X.l);

      L.identity();

      Xp = (X + delta*cd_model->Drift_Function(X) + cd_model->Diffusion_Function(X)*W);
      
      F = (L + cd_model->Ts/( (double) alpha ) * cd_model->J_Drift_Function(X));
      
      J = cd_model->Diffusion_Function(X);
}

//       --------------------        SRK4  :

SRK4_CD_Model::SRK4_CD_Model(void)
{
}
SRK4_CD_Model::SRK4_CD_Model(Continuous_Discrete_Model *m,const int & a):
      Discrete_Approximation_CD_Model(m,a)
{
}


dcovector SRK4_CD_Model::Scheme(const dcovector & X,const dcovector & W){

      dcovector U(X.l), dx1(X.l), dx2(X.l), dx3(X.l), dx4(X.l);

      double delta = cd_model->Ts /( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);

      dx1 =  cd_model->Drift_Function(X) + G*W/delta;

      dx2 =  cd_model->Drift_Function(X + 0.5*delta *dx1)+G*W/delta;

      dx3 =  cd_model->Drift_Function(X + 0.5*delta *dx2)+G*W/delta;

      dx4 =  cd_model->Drift_Function(X + delta *dx3) + G*W/delta; 
  
      U=X+ delta *(dx1+2.*dx2+2.*dx3+dx4)/6.;
  
      return U;
}

dgematrix SRK4_CD_Model::Jx_Scheme(const dcovector &X, const dcovector &W)
{

      dgematrix J1,J2,J3,J4,J,I(X.l,X.l);
      I.identity();
      dcovector U(X.l), dx1(X.l), dx2(X.l), dx3(X.l), dx4(X.l);

      double delta = cd_model->Ts/( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);

      dx1 = cd_model->Drift_Function(X) + G*W/delta;

      dx2 = cd_model->Drift_Function(X + 0.5*delta*dx1) + G*W/delta;

      dx3 = cd_model->Drift_Function(X + 0.5*delta*dx2) + G*W/delta;

      dx4 = cd_model->Drift_Function(X +     delta*dx3) + G*W/delta; 
  
      J1= cd_model->J_Drift_Function(X);
      J2= cd_model->J_Drift_Function(X + 0.5*delta*dx1) * (I+0.5*delta*J1);
      J3= cd_model->J_Drift_Function(X + 0.5*delta*dx2) * (I+0.5*delta*J2);
      J4= cd_model->J_Drift_Function(X +     delta*dx3) * (I+    delta*J3);


      J=I+ delta * (J1+2.*J2+2.*J3+J4)/6.;
  
      return J;
}

dgematrix SRK4_CD_Model::Jw_Scheme(const dcovector &X, const dcovector &W)
{
      dgematrix J1,J2,J3,J4,J;
      
      dcovector U(X.l), dx1(X.l), dx2(X.l), dx3(X.l), dx4(X.l);

      double delta = cd_model->Ts/( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);


      dx1 = cd_model->Drift_Function(X)+ G*W/delta;;

      dx2 = cd_model->Drift_Function(X + 0.5*delta*dx1) + G*W/delta;;

      dx3 = cd_model->Drift_Function(X + 0.5*delta*dx2) + G*W/delta;;

      dx4 = cd_model->Drift_Function(X +     delta*dx3) + G*W/delta;;

      J1= G/delta;
      J2= cd_model->J_Drift_Function(X + 0.5*delta*dx1) * (0.5*delta*J1)  + G/delta;
      J3= cd_model->J_Drift_Function(X + 0.5*delta*dx2) * (0.5*delta*J2)  + G/delta;
      J4= cd_model->J_Drift_Function(X +     delta*dx3) * (    delta*J3)  + G/delta;


      J=(J1+2.*J2+2.*J3+J4)*delta/6.;

      return J;
}

void SRK4_CD_Model::Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &Jw, dcovector &Xp)
{
      double delta = cd_model->Ts /( (double) alpha );
      dcovector U(X.l), dx1(X.l), dx2(X.l), dx3(X.l), dx4(X.l);
      dgematrix J1,J2,J3,J4,I(X.l,X.l);
      I.identity();
      dgematrix G=cd_model->Diffusion_Function(X);

      // compute the prediction mean Xp
      dx1 =  cd_model->Drift_Function(X) + G*W/delta;
      
      dx2 =  cd_model->Drift_Function(X + 0.5*delta *dx1)+G*W/delta;

      dx3 =  cd_model->Drift_Function(X + 0.5*delta *dx2)+G*W/delta;

      dx4 =  cd_model->Drift_Function(X + delta *dx3) + G*W/delta; 
  
      Xp  =  X+ delta *(dx1+2.*dx2+2.*dx3+dx4)/6.;

      // compute Jx 

     J1= cd_model->J_Drift_Function(X);

     J2= cd_model->J_Drift_Function(X + 0.5*delta*dx1) * (I+0.5*delta*J1);
     
     J3= cd_model->J_Drift_Function(X + 0.5*delta*dx2) * (I+0.5*delta*J2);
     
     J4= cd_model->J_Drift_Function(X +     delta*dx3) * (I+    delta*J3);

           
     F=I+ delta * (J1+2.*J2+2.*J3+J4)/6.;
     

     // compude Jw
     J1= G/delta;
     
     J2= cd_model->J_Drift_Function(X + 0.5*delta*dx1) * (0.5*delta*J1)  + G/delta;
     
     J3= cd_model->J_Drift_Function(X + 0.5*delta*dx2) * (0.5*delta*J2)  + G/delta;
     
     J4= cd_model->J_Drift_Function(X +     delta*dx3) * (    delta*J3)  + G/delta;
     
     
     Jw=(J1+2.*J2+2.*J3+J4)*delta/6.;

}
//       --------------------        Heun  :

Heun_CD_Model::Heun_CD_Model(void)
{
}
Heun_CD_Model::Heun_CD_Model(Continuous_Discrete_Model *m,const int & a):
      Discrete_Approximation_CD_Model(m,a)
{
}


dcovector Heun_CD_Model::Scheme(const dcovector & X,const dcovector & W){

      dcovector U(X.l), dx1(X.l), dx2(X.l);

      double delta = cd_model->Ts /( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);

      dx1 = cd_model->Drift_Function(X) + G*W/delta;

      dx2 = cd_model->Drift_Function(X + dx1*delta) + G*W/delta; 
  
      U=X+ (dx1+dx2)*delta/2.;
  
      return U;
}

dgematrix Heun_CD_Model::Jx_Scheme(const dcovector &X, const dcovector &W)
{

      dgematrix J1,J2,J,I(X.l,X.l);
      I.identity();
      dcovector U(X.l), dx1(X.l), dx2(X.l);

      double delta = cd_model->Ts/( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);

      dx1 = cd_model->Drift_Function(X) + G*W/delta;

      dx2 = cd_model->Drift_Function(X +     delta*dx1) + G*W/delta; 
  
      J1= cd_model->J_Drift_Function(X);
      J2= cd_model->J_Drift_Function(X +     delta*dx1) * (I+    delta*J1);


      J=I+ delta * (J1+J2)/2.;
  
      return J;
}

dgematrix Heun_CD_Model::Jw_Scheme(const dcovector &X, const dcovector &W)
{
      dgematrix J1,J2,J;
      
      dcovector U(X.l), dx1(X.l), dx2(X.l);

      double delta = cd_model->Ts/( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);


      dx1 = cd_model->Drift_Function(X) + G*W/delta;

      dx2 = cd_model->Drift_Function(X + delta*dx1)  + G*W/delta;

      J1= G/delta;

      J2= cd_model->J_Drift_Function(X +     delta*dx1) * (    delta*J1)  + G/delta;


      J=(J1+J2)*delta/2.;

      return J;
}

void Heun_CD_Model::Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &J, dcovector &Xp)
{
      dgematrix J1,J2,I(X.l,X.l);
      I.identity();
      dcovector U(X.l), dx1(X.l), dx2(X.l);

      double delta = cd_model->Ts/( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);

      dx1 = cd_model->Drift_Function(X) + G*W/delta;

      dx2 = cd_model->Drift_Function(X + delta*dx1)  + G*W/delta;

      Xp=X+ (dx1+dx2)*delta/2.;

      J1= cd_model->J_Drift_Function(X);

      J2= cd_model->J_Drift_Function(X +     delta*dx1) * (I+    delta*J1);


      F=I+ delta * (J1+J2)/2.;

      J1= G/delta;

      J2= cd_model->J_Drift_Function(X +     delta*dx1) * (    delta*J1)  + G/delta;


      J=(J1+J2)*delta/2.;
}

//       --------------------        OZAKI  :

Ozaki_CD_Model::Ozaki_CD_Model(void)
{
}
Ozaki_CD_Model::Ozaki_CD_Model(Continuous_Discrete_Model *m,const int & a):
      Discrete_Approximation_CD_Model(m,a)
{
}


dcovector Ozaki_CD_Model::Scheme(const dcovector & X,const dcovector & W){
      double delta = cd_model->Ts /( (double) alpha );  

      dgematrix G=cd_model->Diffusion_Function(X);
      dgematrix J=cd_model->J_Drift_Function(X);
      dcovector f=cd_model->Drift_Function(X);

      dgematrix J1=i(J);
      dgematrix R = J1*expm(J*delta);
      R=R-J1;
	
      dcovector U;
  
      return U = X + R*f+G*W;
}

dgematrix Ozaki_CD_Model::Jx_Scheme(const dcovector &X, const dcovector &W)
{

      double delta = cd_model->Ts /( (double) alpha );  

      dgematrix J=cd_model->J_Drift_Function(X);

      dgematrix R = expm(J*delta);
  
      return R;

}

dgematrix Ozaki_CD_Model::Jw_Scheme(const dcovector &X, const dcovector &W)
{
      return cd_model->Diffusion_Function(X);
}

void Ozaki_CD_Model::Get_Linear_Scheme(const dcovector &X,const dcovector &W,dgematrix &F,dgematrix &G, dcovector &Xp)
{
      double delta = cd_model->Ts /( (double) alpha );  
     
      G=cd_model->Diffusion_Function(X);
      dgematrix J=cd_model->J_Drift_Function(X);
      dcovector f=cd_model->Drift_Function(X);
      
      dgematrix J1=i(J);
      F = expm(J*delta);
      dgematrix R = J1*F;
      R=R-J1;
      
      Xp = X + R*f+G*W;
 
}

dgematrix cat(const vector<dgematrix> &V)
{
      int S= V.size();
      int L = V[0].m;
      int C = V[0].n;
      int i,j,k;
      dgematrix J(L,C*S);

      for (i=0; i<L; i++)
            for (j=0; j<C*S; j++)
                  J(i,j) = V[(int)(j/C)](i%L,j%C);
           
      return J;
      
}
