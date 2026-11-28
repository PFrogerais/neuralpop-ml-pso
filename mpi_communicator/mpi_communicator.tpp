template<class T>
MPI_MESSAGE& operator << (MPI_MESSAGE& mpi_message, const T& t)
{
	mpi_message.File.PUSH(ARRAY<unsigned char>(sizeof(T), (unsigned char *) &t));

	return mpi_message;
}

template<class T>
void operator >> (MPI_MESSAGE& mpi_message, T& t)
{

        T *buffer = (T *) (mpi_message.Message.EXPORT() + mpi_message.Pos);
	mpi_message.Pos += sizeof(T);
	t = buffer[0];

}
