#include "moment_function.h"
m_function::m_function(void)
{
      T=0;
      N=1;
}

m_function::m_function(const vector<vector<double> >& Obs, Hippocamp *hippo, double   *_first)
{
      hip=hippo;
      srk4=new SRK4_CD_Model(hip,1);
      N = 1;  
      T=Obs.size();
      F_Obs=FeatureEval(Obs);
      _theta_first=_first;
}

m_function::m_function(const vector<vector<double> > & Obs,Hippocamp *hippo)
{
      hip=hippo;
      srk4=new SRK4_CD_Model(hip,1);
      N = 1;  
      T=Obs.size();
      F_Obs=FeatureEval(Obs);
}

m_function::~m_function(void)
{
      delete srk4;
}

void m_function::SetObservation(const vector<vector<double> > & Obs)
{
      T=Obs.size();
      F_Obs=FeatureEval(Obs);
}


double  m_function::evaluate(const vector<double> & Theta)
{
  
      vector<vector<double> > SigSim;
      vector<vector<double> > X(4);
      vector<vector<double> > VFsim(N);

      vector<double> Fsim(4);

      int i,j,tt;

      double tempErr;
      double w[4]={1.,1.,1.,1e-5};

      SetTheta(Theta);
      srk4->SetSeed(time(0));
      srk4->Init();
      
      for(i=0;i<N;i++)
            {
                  SigSim.clear();
                  srk4->Markovian_Model<double,long double>::Simulate(T,X,SigSim);
                  VFsim[i]=FeatureEval(SigSim);
            }

      for(j=0;j<4;j++)
            {
                  for(i=0;i<N;i++)
                        Fsim[j]+=VFsim[i][j];
                  Fsim[j]/=N;
            }

      tempErr = 0.;
      
      for(tt=0;tt<4;tt++)
            tempErr += w[tt] * (F_Obs[tt]-Fsim[tt]) * (F_Obs[tt]-Fsim[tt]);
      return -tempErr;
}


vector<double> m_function::FeatureEval(const vector<vector<double> > &obs){
      vector<double> S(obs.size());
      vector<double> F(4);
      double var  =0.0;
      double mean =0.0;
      int i,tt;
      double min, max;
      for (i=0;i<obs.size();i++)
            S[i]=obs[i][0];

      for(i=0;i<T;i++)
            mean+=S[i];
      mean/=T;

      for(i=0;i<T;i++)
            var+=(S[i]-mean)*(S[i]-mean);
      var=sqrt(var/T);

      max= min=S[0];

      for(i=1;i<T;i++)
            {
                  if(S[i] < min) min=S[i];
                  if(S[i] > max) max=S[i];
            }

      F[3]=(fabs(max)+fabs(min))/var;

      /* calcul de la dsp */
      vector<double> Spect(SizeFFT);  
      int  nbOfBlocs = T / (int)(SizeFFT/2.0) / 2 - 1;
  
      spctrm(S, Spect, SizeFFT/2, nbOfBlocs, 1);

      /* calcul de l'énergie dans les bandes B0, B1, B2 */
      int B0i = (int)(1. * (double)SizeFFT* hip->Ts); 
      int B0f = (int)(4. *  (double)SizeFFT* hip->Ts);
  
      int B1i = B0f; 
      int B1f = (int)(12. *  (double)SizeFFT* hip->Ts);
  
      int B2i = B1f; 
      int B2f = (int)(64. *  (double)SizeFFT* hip->Ts);
  
      for (i=0;i<3;i++) F[i]=0;
  
      for(tt=B0i;tt<B0f;tt++) F[0] += Spect[tt];
      for(tt=B1i;tt<B1f;tt++) F[1] += Spect[tt];
      for(tt=B2i;tt<B2f;tt++) F[2] += Spect[tt];

      return F;
}

void  m_function::SetTheta(const vector<double> & T)
{
      if (T.size()==Theta.size())
            for(int i=0;i<Theta.size();i++)
                  *(Theta[i])=T[i];
      else cout<<"pb : size(T) ="<<T.size()<<" size (Theta) = "<<Theta.size()<<endl;
}

void  m_function::UParamAdd(double *p)
{
      bool flag=true;
      
      for (int i=0;i<Theta.size();i++)
            if(Theta[i]==p) flag=false;
      if(flag)
            Theta.push_back(p);
      sort(Theta.begin(),Theta.end());
}

void  m_function::UParamDel(double *p)
{
      for (int i=0;i<Theta.size();i++)
            if(Theta[i]==p)
                  Theta.erase(Theta.begin()+i);
}

void  m_function::UParamClear(void)
{
      Theta.clear();
}


void four1(double *data, unsigned long nn, int isign)
{
      unsigned long n,mmax,m,j,istep,i;
      double wtemp,wr,wpr,wpi,wi,theta; 		// Double precision for the trigonometric recurrences. 
      double tempr,tempi;
      n=nn << 1;
      j=1;
      for (i=1;i<n;i+=2) 
            { 			// This is the bit-reversal section of the routine. 
                  if (j > i) 
                        {
                              SWAPS(data[j],data[i]);			// Exchange the two complex numbers.
                              SWAPS(data[j+1],data[i+1]);
                        }
                  m=nn;
                  
                  while (m >= 2 && j > m) 
                        {
                              j -= m;
                              m >>= 1;
                        }
                  j += m;
            }
      // Here begins the Danielson-Lanczos section of the routine.
      mmax=2;
      while (n > mmax) 
            { 			// Outer loop executed log2 nn times.
                  istep=mmax << 1;
                  theta=isign*(6.28318530717959/mmax); 	// Initialize the trigonometric recurrence.
                  wtemp=sin(0.5*theta);
                  wpr = -2.0*wtemp*wtemp;
                  wpi=sin(theta);
                  wr=1.0;
                  wi=0.0;
                  for (m=1;m<mmax;m+=2)
                        { 		// Here are the two nested inner loops.
                              for (i=m;i<=n;i+=istep) 
                                    {
                                          j=i+mmax; 			// This is the Danielson-Lanczos formula:
                                          tempr=wr*data[j]-wi*data[j+1];
                                          tempi=wr*data[j+1]+wi*data[j];
                                          data[j]=data[i]-tempr;
                                          data[j+1]=data[i+1]-tempi;
                                          data[i] += tempr;
                                          data[i+1] += tempi;
                                    }
                              wr=(wtemp=wr)*wpr-wi*wpi+wr; 		// Trigonometric recurrence.
                              wi=wi*wpr+wtemp*wpi+wi;
                        }
                  mmax=istep;
            }
}



void spctrm(const vector<double> & input, vector<double> & p, int m, int k, int ovrlap)
{
      int mm,m44,m43,m4,kk,joffn,joff,j2,j;
      double w,facp,facm,sumw=0.0,den=0.0;
      
      int signalOffset = 0;
      
      mm=m+m; 					//Useful factors.
      m43=(m4=mm+mm)+3;
      m44=m43+1;
      double w1[m4];
      double w2[m];
      facm=m;
      facp=1.0/m;
      
      for (j=1;j<=mm;j++) 
            sumw += (WINDOW(j,facm,facp))*(WINDOW(j,facm,facp));

    
      // Accumulate the squared sum of the weights.
      for (j=1;j<=m;j++) p[j]=0.0; 			// Initialize the spectrum to zero.

      if (ovrlap) 					//Initialize the save half-buffer.
            for (j=1;j<=m;j++) w2[j] = input[signalOffset++];


      for (kk=1;kk<=k;kk++) 
            {
                  // Loop over data set segments in groups of two.
                  for (joff = -1;joff<=0;joff++) 
                        { 		// Get two complete segments into workspace.
                              if (ovrlap) 
                                    {
                                          for (j=1;j<=m;j++) w1[joff+j+j]=w2[j];
                                          for (j=1;j<=m;j++) w2[j] = input[signalOffset++];
                                          joffn=joff+mm;
                                          for (j=1;j<=m;j++) w1[joffn+j+j]=w2[j];
                                    } 
                              else 
                                    {
                                          for (j=joff+2;j<=m4;j+=2)
                                                w1[j] = input[signalOffset++];
                                    }
                        }
                  for (j=1;j<=mm;j++) 
                        { 				// Apply the window to the data.
                              j2=j+j;
                              w=WINDOW(j,facm,facp);
                              w1[j2] *= w;
                              w1[j2-1] *= w;
                        }
                  four1(w1,mm,1); 				// Fourier transform the windowed data.
                  p[1] += ((w1[1]*w1[1])+(w1[2]*w1[2])); 		// Sum results into previous segments.
                  for (j=2;j<=m;j++) 
                        {
                              j2=j+j;
                              p[j] += ((w1[j2]*w1[j2])+(w1[j2-1]*w1[j2-1])
                                       +(w1[m44-j2]*w1[m44-j2])+(w1[m44-j2]*w1[m43-j2]));
                        }
                  den += sumw;
            }


      den *= m4; 						// Correct normalization.
      den = 0;
      for (j=1;j<=m;j++) den += p[j];
      for (j=1;j<=m;j++) p[j] /= den;
}




int m_function::Save(ofstream & file)
{
      hip->Save(file);
      file<<N<<endl;
      return 0;
}

int m_function::Load(ifstream & file)
{
      hip->Load(file);
      file>>N;
      return 0;
}

#ifdef __MPI_USED
void   m_function::mpi_write_msg(MPI_MESSAGE & msg)
{
      int i, Nt= Theta.size();

      msg << F_Obs;
      msg << Nt   ;
      msg << T    ;
      msg << N    ;
	    
      for(i=0; i<Nt; i++)
	    {
		  msg<<(Theta[i]-_theta_first);
	    }

      hip->mpi_write_msg(msg);

}

void   m_function::mpi_read_msg(MPI_MESSAGE & msg)
{
      int i, Nt, D;
      
      msg >> F_Obs;
      msg >> Nt   ;
      msg >> T    ;
      msg >> N    ;

      UParamClear();
      for(i=0; i<Nt; i++)
	    {
		  msg >>D;
		  UParamAdd((double*)(_theta_first+D));
	    }

      hip->mpi_read_msg(msg);

}
#endif
