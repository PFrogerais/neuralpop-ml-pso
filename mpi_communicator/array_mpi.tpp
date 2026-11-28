template <class T2, template<class T> class ARRAY >
MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const ARRAY<T2>& object)
{
	uint i, s = object.SIZE();

	mpi_message << s;
	
	for(i=0;i<s;i++)
	{
		mpi_message << object[i];
	}

	return mpi_message;
}

template <class T2, template<class T> class ARRAY >
void operator >>(MPI_MESSAGE& mpi_message, ARRAY<T2>& object)
{
	uint i, s;

	mpi_message >> s;
	object = ARRAY<T2>(s);

	for(i=0;i<s;i++)
	{
		mpi_message >> object[i];
	}
}
