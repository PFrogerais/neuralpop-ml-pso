#ifndef MPI_COMMUNICATOR_H__INCLUDED
#define MPI_COMMUNICATOR_H__INCLUDED

#include <iostream>

#include <mpi.h>
#include <string>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include "list.h"
#include "array.h"

using namespace std;

#define MPI_COMM_MSG_SENDER_SIZE 5
#define POINT_TO_POINT 0
#define FIND 1

#define COM_TAG 998
#define DIE_TAG 999

typedef int MPI_COMM_MSG_SENDER[MPI_COMM_MSG_SENDER_SIZE];
typedef int MPI_COMM_MSG_SENDER_VALIDATION;
typedef int MPI_COMM_MSG_RECEIVER;

string Get_IP(void);
uint Get_CPU(void);
double Get_POWER(void);

class MPI_REQUEST
{
public:
	int *Buffer;
	MPI_Request *Request;
public:
	MPI_REQUEST(void);
	MPI_REQUEST(int *buffer, MPI_Request *request);
	MPI_REQUEST(const MPI_REQUEST& mpi_request);
	void operator= (const MPI_REQUEST& mpi_request);
	void New(const unsigned int& size);
	void Delete(void);
	void Wait(void);
	int Value(const unsigned int& i) const;
};

void MPI_Clean(void);
void MPI_Complete(void);

class MPI_MESSAGE
{
public:
	QUEUE< ARRAY<unsigned char> > File;
	ARRAY<unsigned char> Message;
	uint Pos;
public:
	MPI_MESSAGE(void);
	void Build(void);
	unsigned char *Get_Message(void) const;
	int Get_Size() const;
};

template<class T> MPI_MESSAGE& operator << (MPI_MESSAGE& mpi_message, const T& object);
template<class T> void operator >> (MPI_MESSAGE& mpi_message, T& object);
template <class T2, template<class T> class T1> MPI_MESSAGE& operator <<(MPI_MESSAGE& mpi_message, const T1<T2>& object);
template <class T2, template<class T> class T1> void operator >>(MPI_MESSAGE& mpi_message, T1<T2>& object);

class MPI_SENDER
{
public:
	int Rank, Recipient;
	ARRAY<int> Recipients;
public:
	MPI_SENDER(void);
	void Send(const int& tag, MPI_MESSAGE& mpi_message, const int& mode = POINT_TO_POINT);
	void Set_Recipients_To_All(void);
	void Set_Recipients(const ARRAY<int>& recipients);
	void Set_Not_Recipients(const ARRAY<int>& not_recipients);
};

class MPI_RECEIVER
{
public:
	int Rank, Tag, Source;
	MPI_MESSAGE Msg;
	SET<int> Not_Source, Not_Tag;
public:
	MPI_RECEIVER(void);
	bool Receive();
	void Set_Tag(const ARRAY<int>& tag);
	void Set_Not_Tag(const ARRAY<int>& not_tag);
	void Set_Source(const ARRAY<int>& source);
	void Set_Not_Source(const ARRAY<int>& not_source);
};

// IMPLEMENTATION
#include "mpi_communicator.tpp"

#endif
