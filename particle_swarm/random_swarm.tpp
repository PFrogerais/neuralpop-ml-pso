template<typename THETA, typename F>
RandomSwarm<THETA,F>::RandomSwarm(void):Swarm<THETA,F>::Swarm(){
}

template<typename THETA, typename F>
void RandomSwarm<THETA,F>::Link(void){
      gsl_rng_env_setup(); 
      gsl_rng * r=gsl_rng_alloc (gsl_rng_taus); 
      gsl_rng_set(r,rand()); 
      int l;
  
  
      int *k=new int[this->Size-1];

      for(int ii=0;ii<this->Size;ii++){
	    l=0;
	    for (int i=0;i<this->Size;i++){
		  if(i!=ii){
			k[l]=i;
			l++;
		  }
	    }
	    int a[Nl];
	    gsl_ran_choose (r, a, Nl, k, this->Size-1, sizeof (int));
    
	    this->Sw[ii]->ClearAdvisor();
	    //    this->Sw[ii]->AddAnAdvisor(this->Sw[ii]);  // chaque particule s'informe elle-meme
	    for(int i=0;i<Nl;i++){
		  this->Sw[ii]->AddAnAdvisor((this->Sw[a[i]]) );
	    }
      }
      delete [] k;
      gsl_rng_free(r);
}

template<typename THETA, typename F>
int RandomSwarm<THETA,F>::Save(ofstream & file){
      if(file){
	    file<<Nl<<endl;
	    Swarm<THETA,F>::Save(file);
      }
      else return 1;
  
      return 0;  
}

template<typename THETA, typename F>
int RandomSwarm<THETA,F>::Load(ifstream & file){
      if(file){
	    file>>Nl;
	    Swarm<THETA,F>::Load(file);
      }
      else return 1;
  
      return 0;
}
template<typename THETA, typename F>
int RandomSwarm<THETA,F>::Load(ifstream & file,ps_function<THETA,F> * func){
      if(file){
	    file>>Nl;
	    Swarm<THETA,F>::Load(file,func);
      }
      else return 1;
  
      return 0;
}
