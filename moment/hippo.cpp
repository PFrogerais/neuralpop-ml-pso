using namespace std;

template<typename V, typename W >
inline W normalDensity(const V & X,const  V & m, const V & sig2){
  return sqrt((W)_1_2pi) * (1/sqrt((W)sig2)) * exp (-0.5*((W)X- (W)m)*((W)X-(W)m)/((W)sig2));
}

template<typename V>
hippocamp_model<V>::~hippocamp_model(void){
  gsl_rng_free(r); 
}

template<typename V>
hippocamp_model<V>::hippocamp_model(void){
  P.A = 5.; 
  P.B = 20.;
  P.G = 50.;

  // Connectivity constants
  P.C1 = 120. ; // C_P_pP
  P.C2 = 120.  ;// C_PP_p
  P.C3 = 30.   ;// C_ISP
  P.C4 = 30.;   // C_PIS
  P.C5 = 40.;   // C_IfP
  P.C6 = 15. ;  // C_IfIs
  P.C7 = 135.;  // C_PIf

  // cstes de tps synaptiques
  P.g = 220.0 ;
  P.a = 100.0 ;
  P.b = 30. ;

  // param. sigmoide
  P.v0 = 6.0 ;
  P.e0 =  2.5 ;
  P.r  =  0.56 ;

  // param of the high pass filter
  P.To  =  0.32  ; //time constant
  P.GPH = 10.0 ;        // Gain
  P.Sigma_V2=0.0;
  //  System noise
  P.MOY =	90.0 ;
  P.SIG =	6.0 ;

  // smpling frequency

  P. Fech =256. ;

  //discretisation frequency
  P.Fsim = 2048.;

  gsl_rng_env_setup(); 
  r = gsl_rng_alloc (gsl_rng_taus); 
  gsl_rng_set(r,time(0));


}
template<typename V>
void  hippocamp_model<V>::set_seed(const int & s){
  gsl_rng_set(r,s);
}

template<typename V>
vector<V>  hippocamp_model<V>::systemFunction_srk2(const vector<V> & State,
						   const vector<V> & W){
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
    Xkp1[i]=U[i]+C[i]*W.at(0);
  return Xkp1;
  
}

template<typename V>
void  hippocamp_model<V>::simulate(vector<V> & Observation,
				   vector<vector<V> > & Xt, 
				   const float & duration){


  Observation.clear();
  Xt.clear();
  vector<V> X(Netat,0.0f),W(1,0.0f),Y(1,0.0),Vn(1,0.0);
  int factor=(int)(P.Fsim/P.Fech);
  int  N=(int)(duration*P.Fsim);

  int Ninit=int(1.0*P.Fsim); // transitoire de 1s
  for (int i=0;i<Ninit;i++){    // suppression du transitoire
    W.at(0)=(V)gsl_ran_gaussian_ziggurat(r,P.SIG/sqrt(P.Fsim));
    X=systemFunction_srk2(X,W);
  }



  int k=0;
  for (int i=0;i<N;i++){
    W.at(0)=(V)gsl_ran_gaussian_ziggurat(r,P.SIG/sqrt(P.Fsim));
    Vn.at(0)=(V)gsl_ran_gaussian_ratio_method(r,sqrt(P.Sigma_V2));
    
    X=systemFunction_srk2(X,W);
    
    if(!(i%factor)){
      Y[0]=X[10]+Vn[0];
      Observation.push_back(Y.at(0));
      k++;
    }
    Xt.push_back(X);
  }
  

}
template<typename V>
void  hippocamp_model<V>::simulate(vector<V>  & Observation,
				   const int & N){
  Observation.clear();

  vector<V> X(Netat,0.0f),W(1,0.0f),Y(1,0.0),Vn(1,0.0);
  int factor=(int)(P.Fsim/P.Fech);

  int Ninit=int(1.0*P.Fsim); // transitoire de 1s
  for (int i=0;i<Ninit;i++){    // suppression du transitoire
    W.at(0)=(float)gsl_ran_gaussian_ziggurat(r,P.SIG/sqrt(P.Fsim));
    X=systemFunction_srk2(X,W);
  }


  for (int i=0;Observation.size()<N;i++){
    W.at(0)=(float)gsl_ran_gaussian_ziggurat(r,P.SIG/sqrt(P.Fsim));
    Vn.at(0)=(float)gsl_ran_gaussian_ratio_method(r,sqrt(P.Sigma_V2));
    
    X=systemFunction_srk2(X,W);
    
    if(!(i%factor)){
      Y[0]=X[10]+Vn[0];
      Observation.push_back(Y[0]);
    }
  }

}


template<typename V>
void  hippocamp_model<V>::simulate(vector<vector<V> > & Observation,
				   vector<vector<V> > & Xt, 
				   const float & duration){

  Observation.clear();
  Xt.clear();

  vector<V> X(Netat,0.0f),W(1,0.0f),Y(1,0.0),Vn(1,0.0);
  int factor=(int)(P.Fsim/P.Fech);
  int  N=(int)(duration*P.Fsim);

  int Ninit=int(1.0*P.Fsim); // transitoire de 1s
  for (int i=0;i<Ninit;i++){    // suppression du transitoire
    W.at(0)=(float)gsl_ran_gaussian_ziggurat(r,P.SIG/sqrt(P.Fsim));
    X=systemFunction_srk2(X,W);
  }


  int k=0;
  for (int i=0;i<N;i++){
    W.at(0)=(float)gsl_ran_gaussian_ziggurat(r,P.SIG/sqrt(P.Fsim));
    Vn.at(0)=(float)gsl_ran_gaussian_ratio_method(r,sqrt(P.Sigma_V2));
    
    X=systemFunction_srk2(X,W);
    
    if(!(i%factor)){
      Y[0]=X[10]+Vn[0];
      Observation.push_back(Y);
      k++;
    }
    Xt.push_back(X);
  }
  

}


template<typename V>
V hippocamp_model<V>::sigmoid(const V & u) {
  return 2*this->P.e0/(1+exp(this->P.r*(this->P.v0-u)));
}
