template <class T2, template<class T> class vector >
MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const vector<T2>& object)
{
	int i, s = object.size();
	mpi_message << s;
	for(i=0;i<s;i++)
	{
		mpi_message << object[i];
	}

	return mpi_message;
}

template <class T2, template<class T> class vector >
void operator >>(MPI_MESSAGE& mpi_message, vector<T2>& object)
{
	int i, s;
	mpi_message >> s; 
 	object = vector<T2>(s);
 	for(i=0;i<s;i++)
 	{
 		mpi_message >> object[i];
 	}
}
