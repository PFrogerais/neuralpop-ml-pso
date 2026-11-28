template<typename THETA,typename F> 
bool mpi_work(ps_function<THETA,F> *f){
      bool loop=true;
      MPI_MESSAGE msg;
      MPI_RECEIVER receiver;
      MPI_SENDER sender;
      vector<THETA> X;
      int k;
      double l;
      sender.Set_Recipients(ARRAY<int>(1,0));
      if(receiver.Receive() ){
	    switch (receiver.Tag)
		  {

		  case DIE_TAG:
			loop=false;
			break;

		  case WORK_TAG :
			receiver.Msg>>k;
			receiver.Msg>>X;
			msg<<k;
			l=f->evaluate(X);
			msg<<l;
			sender.Send(WORK_TAG,msg,POINT_TO_POINT);
			MPI_Clean();
			break ;
		
		  case INIT_TAG :
			f->mpi_read_msg(receiver.Msg);
			clog<<"-- Init done."<<endl;
			break;
		  default :
			;
		  }
      }
      return loop;
}

