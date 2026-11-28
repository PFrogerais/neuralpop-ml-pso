#include "tools.h"
void sort_swarm(const char *filename,
		vector<vector<double> > &DATA){
  double x;
  vector<double> X;
  char c;
  vector<string> vs;
  string s;

  int i,j;
  int D,N;
  ifstream file;

  load_swa_file(filename,vs,N);
  D=vs.size();
  X.resize(D+1);
  file.open(filename);
  getline(file,s);
  while(!file.eof()){
	getline(file,s);
	if(s.find("#")!=string::npos) break;
	stringstream ss(s);
	for (j=0;j<D+1;j++){
	  ss>>X[j];
	}
	DATA.push_back(X);
  }
  file.close();

  N=DATA.size();
  double *v = new double[N];
  for (i=0;i<N;i++)
    v[i]=DATA[i][D];
  size_t *t = new size_t[N];
  gsl_sort_index(t,v,1,N);
  vector<vector<double> > Tmp=DATA;
  for (i=0;i<N;i++){
    DATA[i]=Tmp[t[i]];
  }
  
  delete [] v;
  delete [] t;
}

int load_swa_file(const char *filename, vector<string> & labels, int & it){
  int g,Dimension;
  int i;
  char c;
  ifstream file(filename);
  labels.clear();
  string s;
  stringstream ss1, ss2, ss3;

  if (file){
    getline(file,s);
    do{
      g=file.tellg();
      getline(file,s);
      if (file.eof()) break;
    }while(s.find("#")!=0);
  			
    if(!file.eof()){
      file.seekg(g);
      getline(file,s);
      ss1.str(s);
      ss1>>c;
      ss1>>Dimension;
      getline(file,s);
      ss2.str(s);
      ss2>>c;
      ss2>>it;
      file.seekg(0);
      getline(file,s);
      ss3.str(s);
      ss3.seekg(0);
      ss3>>s;
      labels.resize(Dimension);
      for(i=0;i<Dimension;i++){
	ss3>>labels[i];
      }
    }
    else{
      cout<<"this file is not correctly formatted"<<endl;		
      return 1;
    }
    file.close();
	  
  }
  else{
    cout<<"pb file access !"<<endl;
    return 1;
  }
  return 0;
}
