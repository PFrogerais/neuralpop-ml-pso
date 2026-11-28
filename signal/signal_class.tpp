template <typename T>
Signal<T>::Signal(void){

}
template <typename T>
Signal<T>::Signal(const vector<T> & s){
  S=s;
}
template <typename T>
void Signal<T>::PushBack(const T & x){
  S.push_back(x);
}
template <typename T>
vector<T>  Signal<T>::Interpolate(const int & fact,const int & type){
  int N=S.size();
  double t[N],Y[N];
  for (int i=0;i<N;i++){
    t[i]=i;
    Y[i]=(double)S[i];
  }
  gsl_interp_accel *acc = gsl_interp_accel_alloc();
  gsl_spline *spline = gsl_spline_alloc(gsl_interp_cspline,N);
  gsl_interp *lin = gsl_interp_alloc(gsl_interp_linear,N);
  vector<T> si;

  switch (type){
    
  case SPLINE :
    gsl_spline_init(spline,t,Y,N);
    for(float i=0.0;i<N;i+=1/(float)fact)
      si.push_back((T)gsl_spline_eval (spline, i ,acc));
    break;

  case LIN :
    gsl_interp_init(lin,t,Y,N);
    for(double i=0.0;i<N;i+=1/(double)fact)
      si.push_back((T)gsl_interp_eval (lin, t ,Y ,i ,acc));
    break;

  default :
    cout<< "no interpoltaion"<<endl;
    si=S;
   break;
   }
  return si;
}

template <typename T>
vector<T> Signal<T>::GetSignal(void){
  return S;
}
template<typename T>
void Signal<T>::SetSignal(const vector<T> & s){
  S=s;
}
template<typename T>
void Signal<T>::Save(char *s){
  ofstream file;
  file.open(s);
  if (file.is_open()){
    for (int i=0;i<S.size();i++)
      file<<S.at(i)<<endl;
  }
  else{
    cout<<"pb file"<<endl;
  }
  file.close();
}

template<typename T>
void Signal<T>::Save(char *s, float Dt){
  ofstream file;
  file.open(s);
  if (file.is_open()){
    for (int i=0;i<S.size();i++)
      file<<i*Dt<<'\t'<<S.at(i)<<endl;
  }
  else{
    cout<<"pb file"<<endl;
  }
  file.close();
}
template<typename T>
void Signal<T>::Load(char *FileName){
  T s;
  S.clear();
  cout<<FileName<<endl;
  ifstream file(FileName);
  if (file.is_open())  {
    file.seekg(0);
    while(!file.eof()){
      file >>s;
      S.push_back(s);
    }
    file.close();
  }
  else 
    cout<<"no file ! "<<endl;
}
template<typename T> 
T Signal<T>::Mean(void){
  return(T)((accumulate( S.begin(), S.end(),  (T)0. ))/(T)S.size());
}
template<typename T> 
T Signal<T>::Var(void){
  vector<T> X;
  T m=this->Mean();
  for (int i=0;i<S.size();i++)
    X.push_back((S.at(i)-m)*(S.at(i)-m));
  return (std::accumulate( X.begin(), X.end(),  (T)0. ))/(T)S.size();
}
template<typename T>
Signal<T> Signal<T>::AddNoise(const T & sig2){
  Signal<T> X(S);
  vector<T> n;
  const gsl_rng_type * Ty;
  gsl_rng * r;

  gsl_rng_env_setup(); 
  Ty = gsl_rng_taus; 
  r = gsl_rng_alloc (Ty); 
  gsl_rng_set(r,time(0));
  
  for (int i=0;i<S.size();i++)
    n.push_back((T)gsl_ran_gaussian_ratio_method(r,sqrt(sig2)));
  Signal<T> N(n);
  return (X+N);

}

template<typename T>
Signal<T>& Signal<T>::operator =(const Signal<T>& s){
  S=s.S;
  return *this;
}
// template<typename T>
// Signal<T>& Signal<T>::operator =(const vector<T>& s){
//   S=s;
//   return *this;
// }

template<typename T>
Signal<T> operator +(const Signal<T> &s1,const Signal<T> &s2){
  vector<T> X;
  int N=min(s1.S.size(),s2.S.size());
  for (int i=0;i<N;i++)
    X.push_back(s1.S[i]+s2.S[i]);
  Signal<T> x(X);
  return x;
}


template<typename T>
Signal<T> operator -(const Signal<T> &s1,const Signal<T> &s2){
  vector<T> X;
  int N=min(s1.S.size(),s2.S.size());
  for (int i=0;i<N;i++)
    X.push_back(s1.S[i]-s2.S[i]);
  Signal<T> x(X);
  return x;
}
template<typename T>
ostream & operator<<(ostream &f,const Signal<T> &s){
  vector<float> data=s.S;
  for(int i=0;i<data.size();i++)
     f<<data[i]<<endl;
  return f;
}
template <typename T>
SignalGP<T>::SignalGP(void){
  h = gnuplot_init() ;
}
template <typename T>
SignalGP<T>::SignalGP(const vector<T> & s){
  this->S=s;
  h = gnuplot_init() ;
}

template <typename T>
void SignalGP<T>::Plot(char *title){
  gnuplot_setstyle(h, "lines") ;
  gnuplot_resetplot(h) ;
  double *x=new double[this->S.size()];
  double *y=new double[this->S.size()];
  for(int i=0;i<this->S.size();i++)
    y[i]=(double)this->S[i];
  for(int i=0;i<this->S.size();i++)
    x[i]=(double)i;
  gnuplot_plot_xy(h,x,y,this->S.size(),title);
  delete [] x;
  delete [] y;
}
template <typename T>
void SignalGP<T>::Plot(const vector<T> & X,char *title){
  gnuplot_setstyle(h, "lines") ;
  gnuplot_resetplot(h) ;
  double *x=new double[this->S.size()];
  double *y=new double[this->S.size()];
  for(int i=0;i<this->S.size();i++)
    y[i]=(double)this->S[i];
  for(int i=0;i<this->S.size();i++)
    x[i]=(double)X[i];
  gnuplot_plot_xy(h,x,y,this->S.size(),title);
  delete [] x;
  delete [] y;
}


// ----------   Gnuplot Viewer

template <typename T>
GnuPlotView<T>::GnuPlotView(void){ 
  h = gnuplot_init() ;
}

template <typename T>
void GnuPlotView<T>::AddPlot(const vector<T> &X,
			     const vector<T> &Y,
			     char *s){

  if(xmin<(float)(X[0]) || plots.size()==0)
    xmin=X[0];
  if(xmax>(float)(X[X.size()-1]) || plots.size()==0)
    xmax=X[X.size()-1];
  spanx=xmax-xmin;
  moyx=(xmax+xmin)/2.0;

  plots.push_back(BiDimPlot<T> (X,Y,s));
  Update();
}

template <typename T>
void GnuPlotView<T>::AddPlot(const T &DX,
			     const vector<T> &Y,
			     char *s){
  vector<T> X;  
  for(int i=0;i<Y.size();i++)
    X.push_back((T) i * DX);

  if(xmin<(float)(X[0]) || plots.size()==0)
    xmin=X[0];
  if(xmax>(float)(X[X.size()-1]) || plots.size()==0)
    xmax=X[X.size()-1];
  spanx=xmax-xmin;
  moyx=(xmax+xmin)/2.0;

  plots.push_back(BiDimPlot<T> (X,Y,s));

  Update();
}


template <typename T>
void GnuPlotView<T>::AddPlot(const  vector<T>  &X,
			     const vector< vector<T> > &Yv,
			     char *s){

  int i, N=Yv.size();
  vector<T> Y;
  for(i=0;i<N;i++){
    Y=Yv[i];
    if(xmin<(float)(X[0]) || plots.size()==0)
      xmin=X[0];
    if(xmax>(float)(X[X.size()-1]) || plots.size()==0)
      xmax=X[X.size()-1];
    spanx=xmax-xmin;
    moyx=(xmax+xmin)/2.0;
    
    plots.push_back(BiDimPlot<T> (X,Y,s));
  }
  Update();
    
}

template <typename T>
void GnuPlotView<T>::AddPlot(const T &DX,
			     const  vector<vector<T> > &Yv,
			     char *s){
  vector<T> X ,Y;
  int i,j, N=Yv[0].size();
  
  for(i=0;i<N;i++){
    Y.clear();
    X.clear();
    for(j=0;j<Yv.size();j++){
      X.push_back((T) j * DX);
      Y.push_back(Yv[j][i]);
    }
    if(xmin<(float)(X[0]) || plots.size()==0)
      xmin=X[0];
    if(xmax>(float)(X[X.size()-1]) || plots.size()==0)
      xmax=X[X.size()-1];

    spanx=xmax-xmin;
    moyx=(xmax+xmin)/2.0;
    
    plots.push_back(BiDimPlot<T> (X,Y,s));
  }
  Update();
}

template <typename T>
void GnuPlotView<T>::Replot(void){
  gnuplot_cmd(h,"set xrange[%f:%f]",xmin,xmax);
  Update();
}


template <typename T>
void GnuPlotView<T>::RmPlot(const char *s){
  string stg(s);
  
    for(int i=0;i<plots.size();i++){
      if(stg==plots[i].title)
	plots.erase(plots.begin()+i);
    }
    Update();
}
template <typename T>
void GnuPlotView<T>::Clear(void){
  plots.clear();

  Update();
}

template <typename T>
void GnuPlotView<T>::Update(){

  gnuplot_setstyle(h, "lines") ;
  gnuplot_resetplot(h) ;

  for(int i=0;i<plots.size();i++){

    double *x=new double[plots.at(i).size];
    double *y=new double[plots.at(i).size];

    for(int j=0;j<plots.at(i).size ;j++){
      x[j]=(double)plots.at(i).x.at(j);
      y[j]=(double)plots.at(i).y.at(j);
    }
    int N=plots.at(i).title.size();
    char *buff=new char[N+1];
    plots.at(i).title.copy(buff,N,0);
    buff[N]=0;
    gnuplot_plot_xy(h,x,y,plots.at(i).size,buff);
    delete [] buff;
    delete [] x;
    delete [] y;
  }
}



template <typename T>
void GnuPlotView<T>::ZoomX(float alpha){

  if(alpha!=0.){
    float Delta=xmax-xmin;
    float min=moyx-Delta/(2*alpha);
    float max=moyx+Delta/(2*alpha);
    spanx=max-min;

    gnuplot_cmd(h,"set xrange[%f:%f]",min,max);
    gnuplot_cmd(h,"replot");
  }
}
template <typename T>
void GnuPlotView<T>::MoveX(float x){
  moyx=x;
  float min=moyx-spanx/2.;
  float max=moyx+spanx/2.;
  gnuplot_cmd(h,"set xrange[%f:%f]",min,max);
  gnuplot_cmd(h,"replot");

}
template <typename T>
BiDimPlot<T>::BiDimPlot(const vector<T> &X,
			const vector<T> &Y,
			char *s){
  x=X;
  y=Y;
  if (X.size()==Y.size())
    size=X.size();
  else
    cout<<"pb size X != size Y "<<endl;
  title=string(s);
}

template <typename T>
BiDimPlot<T>::BiDimPlot(void){
  size=0;
}

template <typename T>
int GnuPlotView<T>::Cut(BiDimPlot<T> &p, const char *s){
  string stg(s);
  int i;

  bool flag=false;
  for(i=0;i<plots.size();i++)
    if(stg==plots[i].title){
      p=plots[i];
      flag=true;
    }
  if (flag){    
    float Min=max((float)p.x[0],moyx-spanx/2);
    float Max=min((float)p.x[p.x.size()-1],moyx+spanx/2);
    cout<<Min<<"   "<<Max<<endl;
    for(i=0; i<p.x.size(); i++){
      if((float)(p.x[i])>=Min)      break;
    }
    p.x.erase(p.x.begin(),p.x.begin()+i);
    p.y.erase(p.y.begin(),p.y.begin()+i);
    
    for(i=0; i<p.x.size(); i++){
      if((float)(p.x[i])>=Max)      break;
    }
    p.x.erase(p.x.begin()+i,p.x.end());
    p.y.erase(p.y.begin()+i,p.y.end());
  }
  else{
    cout<<"no plot to cut !"<<endl;
    return 1;
  }
return 0;

}
