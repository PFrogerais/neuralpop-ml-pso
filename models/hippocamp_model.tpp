template<typename V, typename W >
W normalDensity(const V & X,const  V & m, const V & sig2){
      return sqrt((W)_1_2pi) * (1/sqrt((W)sig2)) * exp (-0.5*((W)X- (W)m)*((W)X-(W)m)/((W)sig2));
}



template< typename V, typename W>
Hippocamp_Model<V,W>::Hippocamp_Model(void):Markovian_Opt_Model<V,W>::Markovian_Opt_Model()
{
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
      P.C7 = 121.5;  // C_PIf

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
      P.GPH = 10.0 ;        // Gain
      P.Sigma_V2=1.0;
      //  System noise
      P.MOY =   90.0 ;
      P.SIG =   6.0 ;

      // smpling frequency

      P. Fech =256. ;

      //discretisation frequency
      P.Fsim = 256.;
      M0.resize(Netat);

      init_mode = __RAN_INIT;

      SetInitCloud();
}
template< typename V, typename W>
Hippocamp_Model<V,W> & Hippocamp_Model<V,W>::operator=(const Hippocamp_Model<V,W> & H)
{

      P=H.P;
      const double* p1=&(H.P.A);
      double* p2=&(P.A);
      int D;
      int N=H.Theta.size();

      this->Theta.resize(N);

      for(int i=0;i<N;i++)
	    {
            D=H.Theta[i]-p1;
            this->Theta[i]=p2+D;
      }

      return (*this);
}


template< typename V, typename W>
void Hippocamp_Model<V,W>::SetTheta(const vector<double> & T)
{

      Markovian_Model<V,W>::SetTheta(T);

      SetInitCloud();
}


template< typename V, typename W>
void Hippocamp_Model<V,W>::SetInitCloud(void)
{
      vector<WeightedSample<V,W> > Selected;
      vector<V> Obs;
      vector<vector<V> > X,Y; 
      double sig=P.SIG;
      double F=P.Fsim;
      int i,j;

      P.SIG=0.;
      P.Fsim=256.;
      int N=(int)((P.Fsim)*4.); // simulation sur 4 s. sans bruit
      this->Simulate(N,X,Y);
      P.SIG=sig;
      P.Fsim=F;
      M0.zero();
      for (i=0;i<N;i++)
            M0+=std_to_lapack(X[i]);
      M0/=(double)N;
  
  
      vector<WeightedSample<V,W> > Cloud(N);

      for(i=0;i<N;i++){
            Cloud[i].Value=(X[i]);
            Cloud[i].Weight=1./(W)(N);
      }
      Selector.WeightedSampleSet(Cloud);
}

template< typename V, typename W>
void Hippocamp_Model<V,W>::SetSeed(const int & s)
{
      Markovian_Model<V,W>::SetSeed(s);
      Selector.SetSeed(s);
}


template< typename V, typename W>
vector<V> Hippocamp_Model<V,W>::DrawInit(void)
{
      vector<WeightedSample<V,W> > Selected;
      vector<V> X(Netat,0.),A;

      switch(init_mode){
    
      case __MEAN_INIT :
            X= lapack_to_std(M0);
            break;
      case __ZERO_INIT :
            break;
      case __RAN_INIT :
            Selected=Selector.Draw(1,NORMAL);
            X = Selected[0].Value;
            break;
      default :
            break;
      }
      A= this->InitDrawTrackedParameters();
      for (int i=0;i<A.size();i++)
            X.push_back(A[i]);
      this->SetAlpha(A);
  
      return X;
      // dcovector X;
      //   multivariate_normal_draw(X,r,R0);
      //  return lapack_to_std(M0);
}

template< typename V, typename W>
void  Hippocamp_Model<V,W>::Simulate(const int & N, vector<vector<V> > & X , vector<vector<V> >& Y)
{
      vector<V> X0(Netat,0.);
      X.clear();
      Y.clear();

      for (int i=1;i<3.*(P.Fsim);i++)  //transitoire 1s
            X0=DrawTransition(X0);
      X.push_back(X0);
      Y.push_back(DrawObservation(X[0]));

      for (int i=1;i<N;i++){
            X.push_back(DrawTransition(X[i-1]));
            Y.push_back(DrawObservation(X[i]));
      }

}

template< typename V, typename W>
vector<V> Hippocamp_Model<V,W>::DrawTransition(const vector<V> & Xkm1)
{
      vector<V> w(1),X;
      int N=(int)(P.Fsim/P.Fech);
      double f=P.Fsim;
      P.Fsim=(double)(N) * P.Fech;
      int i;
      X=Xkm1;
      for (i=0;i<N;i++){
            w.at(0)=(V)gsl_ran_gaussian(this->r,P.SIG/sqrt(P.Fsim));
            X=Function_SRK2(X,w);
      }
      P.Fsim=f;
      return X;
}


template< typename V, typename W>
W Hippocamp_Model<V,W>::ObservationDensity(const vector<V> & Y, const vector<V>  &X)
{
      return normalDensity<V,W>(Y[0],X[10],P.Sigma_V2);
}

template< typename V, typename W>
vector<V> Hippocamp_Model<V,W>::DrawObservation(const vector<V> & X)
{
      vector<V> Y(1); 
      Y[0]= X[10]+(V)gsl_ran_gaussian(this->r,sqrt(P.Sigma_V2));
      return Y;
}

template< typename V, typename W>
vector<V> Hippocamp_Model<V,W>::DrawOptimal(const vector<V> & Yk,const vector<V> & Xkm1)
{
      P.Fsim=P.Fech;

      vector<V> Xk(Netat,0.0);
      V Dt=1/P.Fsim;
      vector<V> C(Netat,0.0);
      C[1]= 0.5*P.a*P.A*Dt;
      C[6]= -(P.a*P.a)*P.A*Dt+P.a*P.A;
      C[10]= 0.5*P.a*P.A*Dt*P.GPH;
      vector<V> H(Netat,0.);
      H[10]=1.;
      V sig_w2=P.SIG*P.SIG/P.Fsim;
      V sig_v2=P.Sigma_V2;
      V alpha= sig_w2/(C[10]*C[10]*sig_w2+sig_v2);
      vector<V> N(1,0.);
      vector<V> fk=Function_SRK2(Xkm1,N);
      vector<V> mk=fk;
      for(int i=0;i<mk.size();i++)
            mk[i]+=C[i]*(C[10]*alpha*(Yk[0] -fk[10]) );


      V w=(V)gsl_ran_gaussian(this->r,sqrt(sig_v2*alpha));
      for(int i=0;i<mk.size();i++)
            Xk[i]=mk[i]+C[i]*w;

      int Na = this->Alpha.size();
      vector<V> A(Na);

      for (int i=0;i<Na;i++)
            A[i]=Xkm1[i+Netat];
      A=this->DrawTrackedParameters(A);

      for (int i=0;i<A.size();i++)
            Xk.push_back(A[i]);
      this->SetAlpha(A);

      return Xk;
}

template< typename V, typename W>
W Hippocamp_Model<V,W>::ObsOptimalDensity(const vector<V> & yn, const vector<V> & xk)
{
      float Dt=1/P.Fsim;
      float c10=0.5*P.a*P.A*Dt*P.GPH;

      float Sigma_W2=P.SIG*P.SIG/P.Fsim;

      float Sig2=Sigma_W2*c10*c10 + P.Sigma_V2;

      float u10= 0.5*Dt*(-xk[10]/P.To+(xk[6]-xk[8]-xk[7])*P.GPH)+xk[10]+0.5*(-1.0/P.To*(Dt*(-xk[10]/P.To+(xk[6]-xk[8]-xk[7])*P.GPH)+xk[10])+(xk[6]-Dt*(-2.0e+00*P.b*xk[7]-(P.b*P.b)*xk[2]+P.B*P.b*sigmoid(xk[0]*P.C3)*P.C4)-Dt*(-(P.g*P.g)*xk[3]+P.g*P.G*sigmoid(-xk[4]*P.C6+P.C5*xk[0])*P.C7-2.0e+00*P.g*xk[8])-xk[8]-xk[7]+(-(P.a*P.a)*xk[1]+(P.MOY+P.C2*sigmoid(P.C1*xk[0]))*P.a*P.A-2.0e+00*xk[6]*P.a)*Dt)*P.GPH)*Dt;

      return normalDensity<V,W>(yn.at(0),u10,Sig2);
}

template< typename V, typename W>
void Hippocamp_Model<V,W>::Save(char* filename)
{
      ofstream f(filename);
      f<<init_mode<<endl;
      f<<P.A <<endl;
      f<<P.B <<endl;
      f<<P.G <<endl;
      f<<P.C1 <<endl;
      f<<P.C2<<endl;
      f<<P.C3<<endl;
      f<<P.C4<<endl;
      f<<P.C5<<endl;
      f<<P.C6<<endl;
      f<<P.C7<<endl;
      f<<P.g <<endl;
      f<<P.a <<endl;
      f<<P.b <<endl;
      f<<P.v0<<endl;
      f<<P.e0<<endl;
      f<<P.r <<endl;
      f<<P.To<<endl;
      f<<P.GPH<<endl;
      f<<P.Sigma_V2<<endl;
      f<<P.MOY <<endl;
      f<<P.SIG<<endl;
      f<<P.Fech<<endl;
      f<<P.Fsim<<endl;

      f<<this->Theta.size()<<endl;
      double * p=&(P.A);
      for(int i=0;i<this->Theta.size();i++)
            f<<this->Theta[i]-p<<endl;
      f.close();
}
template< typename V, typename W>
void Hippocamp_Model<V,W>::Load(char* filename)
{
      ifstream f(filename);
      f>>init_mode;
      f>>P.A ;
      f>>P.B ;
      f>>P.G ;
      f>>P.C1;
      f>>P.C2;
      f>>P.C3;
      f>>P.C4;
      f>>P.C5;
      f>>P.C6;
      f>>P.C7;
      f>>P.g ;
      f>>P.a ;
      f>>P.b ;
      f>>P.v0;
      f>>P.e0;
      f>>P.r ;
      f>>P.To;
      f>>P.GPH ;
      f>>P.Sigma_V2;
      f>>P.MOY ;
      f>>P.SIG;
      f>>P. Fech;
      f>>P.Fsim;
      int s;
      int k;
      double* p=&(P.A);
      f>>s;
      this->UParamClear();
      for(int i=0;i<s;i++){
            f>>k;
            this->UParamAdd(p+k);
      }
    
      f.close();
}


template< typename V, typename W>
int Hippocamp_Model<V,W>::Save(ofstream & f){
      if(f){
            f<<init_mode<<endl;
            f<<P.A <<endl;
            f<<P.B <<endl;
            f<<P.G <<endl;
            f<<P.C1 <<endl;
            f<<P.C2<<endl;
            f<<P.C3<<endl;
            f<<P.C4<<endl;
            f<<P.C5<<endl;
            f<<P.C6<<endl;
            f<<P.C7<<endl;
            f<<P.g <<endl;
            f<<P.a <<endl;
            f<<P.b <<endl;
            f<<P.v0<<endl;
            f<<P.e0<<endl;
            f<<P.r <<endl;
            f<<P.To<<endl;
            f<<P.GPH<<endl;
            f<<P.Sigma_V2<<endl;
            f<<P.MOY <<endl;
            f<<P.SIG<<endl;
            f<<P.Fech<<endl;
            f<<P.Fsim<<endl;
    
            f<<this->Theta.size()<<endl;
            double * p=&(P.A);
            for(int i=0;i<this->Theta.size();i++)
                  f<<this->Theta[i]-p<<endl;
      }else return 1;
      return 0;
}
template< typename V, typename W>
int Hippocamp_Model<V,W>::Load(ifstream &f)
{
      if(f){
            f>>init_mode;
            f>>P.A ;
            f>>P.B ;
            f>>P.G ;
            f>>P.C1;
            f>>P.C2;
            f>>P.C3;
            f>>P.C4;
            f>>P.C5;
            f>>P.C6;
            f>>P.C7;
            f>>P.g ;
            f>>P.a ;
            f>>P.b ;
            f>>P.v0;
            f>>P.e0;
            f>>P.r ;
            f>>P.To;
            f>>P.GPH ;
            f>>P.Sigma_V2;
            f>>P.MOY ;
            f>>P.SIG;
            f>>P. Fech;
            f>>P.Fsim;
            int s;
            int k;
            double* p=&(P.A);
            f>>s;
            this->UParamClear();
            for(int i=0;i<s;i++){
                  f>>k;
                  this->UParamAdd(p+k);
            }
      } else return 1;
      return 0;
}


template< typename V, typename W>
vector<V>  Hippocamp_Model<V,W>::Function_SRK2(const vector<V> & State, vector<V> & Noise)
{
      vector<V>  Xkp1(Netat,0.0),U(Netat,0.0),C(Netat,0.0);

      float Dt=1/P.Fsim;
  
      C[1]= 0.5*P.a*P.A*Dt;
  
  
      C[6]= -(P.a*P.a)*P.A*Dt+P.a*P.A;
  
  
      C[10]= 0.5*P.a*P.A*Dt*P.GPH;
  
      U[0]= 0.5*State[5]*Dt+State[0]+0.5*Dt*(State[5]+Dt*(-2.0*State[5]*P.a-State[0]*(P.a*P.a)+P.a*P.A*sigmoid(-State[3]-State[2]+State[1])));
  
      U[1]= 0.5*Dt*(State[6]+(-(P.a*P.a)*State[1]+(P.MOY+P.C2 *sigmoid(P.C1 *State[0]))*P.a*P.A-2.0*State[6]*P.a)*Dt)+0.5*State[6]*Dt+State[1];
  
      U[2]= 0.5*Dt*(Dt*(-2.0*P.b*State[7]-(P.b*P.b)*State[2]+P.B*P.b*sigmoid(State[0]*P.C3 )*P.C4 )+State[7])+0.5*Dt*State[7]+State[2];
  
      U[3]= 0.5*(Dt*(-(P.g*P.g)*State[3]+P.g*P.G*sigmoid(-State[4]*P.C6 +P.C5 *State[0])*P.C7 -2.0*P.g*State[8])+State[8])*Dt+State[3]+0.5*Dt*State[8];
  
      U[4]= 0.5*Dt*(State[9]+Dt*(-2.0*P.b*State[9]-(P.b*P.b)*State[4]+P.B*P.b*sigmoid(State[0]*P.C3 )))+State[4]+0.5*State[9]*Dt;
  
      U[5]= State[5]+0.5*Dt*(-2.0*State[5]*P.a-State[0]*(P.a*P.a)+P.a*P.A*sigmoid(-State[3]-State[2]+State[1]))+0.5*(-2.0*P.a*(State[5]+Dt*(-2.0*State[5]*P.a-State[0]*(P.a*P.a)+P.a*P.A*sigmoid(-State[3]-State[2]+State[1])))-(P.a*P.a)*(State[5]*Dt+State[0])+P.a*P.A*sigmoid(-State[3]-Dt*State[8]+State[6]*Dt-Dt*State[7]-State[2]+State[1]))*Dt;
  
      U[6]= State[6]+0.5*Dt*(-(P.a*P.a)*(State[6]*Dt+State[1])-2.0*P.a*(State[6]+(-(P.a*P.a)*State[1]+(P.MOY+P.C2 *sigmoid(P.C1 *State[0]))*P.a*P.A-2.0*State[6]*P.a)*Dt)+P.a*P.A*(P.C2 *sigmoid(P.C1 *(State[5]*Dt+State[0]))+P.MOY))+0.5*(-(P.a*P.a)*State[1]+(P.MOY+P.C2 *sigmoid(P.C1 *State[0]))*P.a*P.A-2.0*State[6]*P.a)*Dt;
  
      U[7]= 0.5*Dt*(-2.0*P.b*State[7]-(P.b*P.b)*State[2]+P.B*P.b*sigmoid(State[0]*P.C3 )*P.C4 )+0.5*(P.B*P.b*sigmoid(P.C3 *(State[5]*Dt+State[0]))*P.C4 -2.0*P.b*(Dt*(-2.0*P.b*State[7]-(P.b*P.b)*State[2]+P.B*P.b*sigmoid(State[0]*P.C3 )*P.C4 )+State[7])-(Dt*State[7]+State[2])*(P.b*P.b))*Dt+State[7];
  
      U[8]= 0.5*(P.G*P.g*sigmoid(-(State[4]+State[9]*Dt)*P.C6 +P.C5 *(State[5]*Dt+State[0]))*P.C7 -(State[3]+Dt*State[8])*(P.g*P.g)-2.0*(Dt*(-(P.g*P.g)*State[3]+P.g*P.G*sigmoid(-State[4]*P.C6 +P.C5 *State[0])*P.C7 -2.0*P.g*State[8])+State[8])*P.g)*Dt+0.5*Dt*(-(P.g*P.g)*State[3]+P.g*P.G*sigmoid(-State[4]*P.C6 +P.C5 *State[0])*P.C7 -2.0*P.g*State[8])+State[8];
  
      U[9]= State[9]+0.5*Dt*(-2.0*P.b*State[9]-(P.b*P.b)*State[4]+P.B*P.b*sigmoid(State[0]*P.C3 ))+0.5*Dt*(P.B*P.b*sigmoid(P.C3 *(State[5]*Dt+State[0]))-2.0*P.b*(State[9]+Dt*(-2.0*P.b*State[9]-(P.b*P.b)*State[4]+P.B*P.b*sigmoid(State[0]*P.C3 )))-(P.b*P.b)*(State[4]+State[9]*Dt));
  
      U[10]= 0.5*Dt*(-State[10]/P.To+(State[6]-State[8]-State[7])*P.GPH)+State[10]+0.5*(-1.0/P.To*(Dt*(-State[10]/P.To+(State[6]-State[8]-State[7])*P.GPH)+State[10])+(State[6]-Dt*(-2.0*P.b*State[7]-(P.b*P.b)*State[2]+P.B*P.b*sigmoid(State[0]*P.C3 )*P.C4 )-Dt*(-(P.g*P.g)*State[3]+P.g*P.G*sigmoid(-State[4]*P.C6 +P.C5 *State[0])*P.C7 -2.0*P.g*State[8])-State[8]-State[7]+(-(P.a*P.a)*State[1]+(P.MOY+P.C2 *sigmoid(P.C1 *State[0]))*P.a*P.A-2.0*State[6]*P.a)*Dt)*P.GPH)*Dt;
  
  
  
      for(int i=0;i<Netat;i++)
            Xkp1[i]=U[i]+C[i]*Noise[0];
      return Xkp1;
}

template<typename V,typename W>
V Hippocamp_Model<V,W>::sigmoid(const V & u) 
{
      return 2*this->P.e0/(1+exp(this->P.r*(this->P.v0-u)));
}

template< typename V, typename W>
ostream& operator<<(ostream &s, const Hippocamp_Model<V,W> &H)
{
      s<<H.init_mode<<endl;
      s<<H.P;
      s<<H.Theta.size()<<endl;

      const double * p=&(H.P.A);

      for(int i=0;i<H.Theta.size();i++)
            s<<H.Theta[i]-p<<endl;
      return s;
}

template< typename V, typename W>
void operator>>(istream &s, Hippocamp_Model<V,W> &H)
{
      s>>H.init_mode;
      s>>H.P;
      int N,k;
      s>>N;
      double * p=&(H.P.A);

      for(int i=0;i<N;i++){
            s>>k;
            H.UParamAdd(p+k);
      }
}


#ifdef __MPI_USED

template<typename V,typename W>
void    Hippocamp_Model<V,W>::mpi_write_msg(MPI_MESSAGE & msg)
{
      msg<<*(this);
}
template<typename V,typename W>
void   Hippocamp_Model<V,W>::mpi_read_msg(MPI_MESSAGE & msg)
{
      msg>>*(this);
}

template< typename V, typename W>
void operator >>(MPI_MESSAGE& mpi_message, Hippocamp_Model<V,W> & s)
{
      mpi_message >>s.P;
      mpi_message >>s.init_mode;
      int N,D;
      const  double *p;
      p=&(s.P.A);
      mpi_message >> N;
      s.UParamClear();
      for(int i=0;i<N;i++){
            mpi_message >>D;
            s.UParamAdd((double *)(p+D));
      }
}
template< typename V, typename W>
MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const Hippocamp_Model<V,W>& s)
{
      const double *p;
      int D;

      mpi_message <<s.P;
      mpi_message <<s.init_mode;

      p=&(s.P.A);

      mpi_message <<s.Theta.size();

      for(int i=0;i<s.Theta.size();i++){
            D=s.Theta[i]-p;
            mpi_message<<D;
      }
      return mpi_message;
}

#endif


