#include "mpi_communicator.h"

QUEUE<MPI_REQUEST> MPI_Garbage;

string Get_IP(void)
{
	string out;
	ifstream is;
	char buffer[1024];

	system("echo $(ifconfig  | grep \"inet adr:\" | grep -v \"127.0.0.1\" | cut -d: -f2 | cut -d\" \" -f1) > /tmp/aux_ip");
	is.open("/tmp/aux_ip",ifstream::in);
	is.getline(buffer,1024);
	is.close();
	system("rm -f /tmp/aux_ip");
	
	out = buffer;

	return out;
}

uint Get_CPU(void)
{
	uint out;
	ifstream is;
	char buffer[1024];


	string s = string("echo $(($(cat /proc/cpuinfo | grep \"cpu cores\" | wc -l)*$(cat /proc/cpuinfo | grep \"cpu cores\" | head -1 | sed s/[[:blank:]]//g | cut -d\":\" -f2))) > /tmp/aux_cpu");

	system(s.c_str());
	is.open("/tmp/aux_cpu",ifstream::in);
	is.getline(buffer,1024);
	is.close();
	system("rm -f /tmp/aux_cpu");

	istringstream iss(buffer);
	iss >> out;

	return out;
}

double Get_POWER(void)
{
	double out;
	ifstream is;
	char buffer[1024];

	string s = string("echo $(cat /proc/cpuinfo | grep \"cpu MHz\" | head -1 | sed s/[[:blank:]]//g | cut -d\":\" -f2) > /tmp/aux_power");

	system(s.c_str());
	is.open("/tmp/aux_power",ifstream::in);
	is.getline(buffer,1024);
	is.close();
	system("rm -f /tmp/aux_power");

	istringstream iss(buffer);
	iss >> out;

	out *= 1e6;

	return out;
}


MPI_REQUEST::MPI_REQUEST(void)
{
	Buffer = NULL;
	Request = NULL;
}

MPI_REQUEST::MPI_REQUEST(int *buffer, MPI_Request *request)
{
	Buffer = buffer;
	Request = request;
}

MPI_REQUEST::MPI_REQUEST(const MPI_REQUEST& mpi_request)
{
	Buffer = mpi_request.Buffer;
	Request = mpi_request.Request;
}

void MPI_REQUEST::operator= (const MPI_REQUEST& mpi_request)
{
	Buffer = mpi_request.Buffer;
	Request = mpi_request.Request;
}

void MPI_REQUEST::New(const unsigned int& size)
{
	Buffer = new int[size];
	Request = new MPI_Request;
}

void MPI_REQUEST::Delete(void)
{
	delete[] Buffer;
	delete Request;
}

void MPI_REQUEST::Wait(void)
{
	MPI_Wait(Request, MPI_STATUS_IGNORE);
}

MPI_COMM_MSG_RECEIVER MPI_REQUEST::Value(const unsigned int& i) const
{
	return Buffer[i];
}

void MPI_Complete(void)
{
	MPI_REQUEST req;

	while(!(MPI_Garbage.EMPTY()))
	{
		req = MPI_Garbage.POP();
		req.Wait();
		req.Delete();
	}
	MPI_Finalize();
}
void MPI_Clean(void)
{
	MPI_REQUEST req;

	while(!(MPI_Garbage.EMPTY()))
	{
		req = MPI_Garbage.POP();
		req.Wait();
		req.Delete();
	}
}


MPI_MESSAGE::MPI_MESSAGE(void)
{
	Pos = 0;
}

void MPI_MESSAGE::Build(void)
{
	uint size = 0 , i, j;

	if(!File.EMPTY())
	{
		File.BEGIN();
		while(true)
		{
			size += File.CURRENT().SIZE();

			if(File.EOL())
			{
				break;
			}
			else
			{
				++File;
			}
		}

		Message = ARRAY<unsigned char>(size);

		j = 0;
		File.BEGIN();
		while(true)
		{
			for(i=0;i<File.CURRENT().SIZE();i++,j++)
			{
				Message[j] = File.CURRENT()[i];
			}

			if(File.EOL())
			{
				break;
			}
			else
			{
				++File;
			}
		}
	}
}

unsigned char *MPI_MESSAGE::Get_Message(void) const
{
	return Message.EXPORT();
}

int MPI_MESSAGE::Get_Size() const
{
	return (int) Message.SIZE();
}

MPI_SENDER::MPI_SENDER(void)
{
	MPI_Comm_rank(MPI_COMM_WORLD, &Rank);
	Set_Recipients_To_All();
}

void MPI_SENDER::Send(const int& tag, MPI_MESSAGE& mpi_message, const int& mode)
{
	unsigned int i, n = Recipients.SIZE();

	// Construction du message
	mpi_message.Build();

	// Parametres de la communication
	int id, size;
	id = Rank;			// Convention : 1-1000 pour les comms et >1000 pour les taches
	size = mpi_message.Get_Size();	// Taille du message

	// Recherche d'un noeud disponible pour la tache

		// Envoi d'un avis de recherche de noeud a tous les noeuds
	MPI_COMM_MSG_SENDER comm_msg_send;
	comm_msg_send[0] = id;
	comm_msg_send[1] = size;
	comm_msg_send[2] = mode;
	comm_msg_send[3] = tag;
	comm_msg_send[4] = 0; //power

	for(i=0;i<n;i++)
	{
		MPI_Send(comm_msg_send, MPI_COMM_MSG_SENDER_SIZE, MPI_INT, Recipients[i], COM_TAG, MPI_COMM_WORLD);
	}

	if(mode == FIND)
	{
		// Communication FIND

			// Attente d'un noeud acceptant
	
				// Demarrage du processus d'attente non bloquant d'un noeud disponible aupres de tous les noeuds
		ARRAY<MPI_REQUEST> reqs(n);
		ARRAY<bool> available(n, true), tested(n,false);
	
		for(i=0;i<n;i++)
		{
			reqs[i].New(1);
			MPI_Irecv(reqs[i].Buffer, 1, MPI_INT, Recipients[i], id, MPI_COMM_WORLD, reqs[i].Request);
		}
	
				// Attente du premier noeud pret
		bool wait = true;
		int rank_receiver, flag;
	
		while(wait)
		{
			for(i=0;i<n;i++)
			{
				if(available[i])
				{
					flag = 0;
					MPI_Test(reqs[i].Request,&flag,MPI_STATUS_IGNORE);

					if(flag)
					{	
						if(reqs[i].Value(0))
						{
							rank_receiver = Recipients[i];
							wait = false;
							break;
						}
						else
						{
							available[i] = false;
						}

						tested[i] = true;
						reqs[i].Delete();
					}
				}
			}
		}

		Recipient = rank_receiver;

				// Garbage messages collection
		for(i=0;i<n;i++)
		{
			if(!(tested[i]))
			{
				MPI_Garbage.PUSH(reqs[i]);

			}
		}
	
		// Information des noeuds de leur selection (ou pas) pour la tache
		MPI_COMM_MSG_SENDER_VALIDATION comm_msg_sender_validation;
	
		for(i=0;i<n;i++)
		{
			MPI_REQUEST req;
			req.New(1);
			req.Buffer[0] = (Recipients[i] == rank_receiver) ? 1 : 0;
			MPI_Isend(req.Buffer, 1, MPI_INT, Recipients[i], id, MPI_COMM_WORLD, req.Request);
 			MPI_Garbage.PUSH(req);
		}
	
		// Envoi effectif du message au noeud actif
		MPI_Send(mpi_message.Get_Message(), size, MPI_UNSIGNED_CHAR, rank_receiver, id, MPI_COMM_WORLD);
	}
	else
	{
		// Communication POINT_TO_POINT
		for(i=0;i<n;i++)
		{
			MPI_Send(mpi_message.Get_Message(), size, MPI_UNSIGNED_CHAR, Recipients[i], id, MPI_COMM_WORLD);
		}
	}

	// Vidande du message
	mpi_message = MPI_MESSAGE();
}

void MPI_SENDER::Set_Recipients_To_All(void)
{
	unsigned int i, j = 0;
	int size;

	MPI_Comm_size(MPI_COMM_WORLD, &size);

	Recipients = ARRAY<int>(size-1);

	for(i=0;i<size;i++)
	{
		if(i!=Rank)
		{
			Recipients[j] = i;
			j++;
		}
	}
}

void MPI_SENDER::Set_Recipients(const ARRAY<int>& recipients)
{
	Recipients = recipients;
}

void MPI_SENDER::Set_Not_Recipients(const ARRAY<int>& not_recipients)
{
	SET<int> recipients_set(Recipients.SIZE(),Recipients.EXPORT());
	SET<int> not_recipients_set(not_recipients.SIZE(),not_recipients.EXPORT());

	recipients_set = SUB(recipients_set,not_recipients_set);

	int *buffer = recipients_set.EXPORT();

	Recipients = ARRAY<int>(recipients_set.LEN(), buffer);

	delete[] buffer;
}

MPI_RECEIVER::MPI_RECEIVER(void)
{
	MPI_Comm_rank(MPI_COMM_WORLD, &Rank);
}

bool MPI_RECEIVER::Receive()
{
	bool out;

	// Initialisation
	Msg = MPI_MESSAGE();

	// Declaration des parametres de la communication
	int id, size, mode, rank_sender;

	// Attente d une requete pour une tache
	MPI_COMM_MSG_SENDER comm_msg_send;

	MPI_Recv(comm_msg_send, MPI_COMM_MSG_SENDER_SIZE, MPI_INT, MPI_ANY_SOURCE, COM_TAG, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

	// Reception de la requete de tache
	id = comm_msg_send[0];
	size = comm_msg_send[1];
	mode = comm_msg_send[2];
	Tag = comm_msg_send[3];
	// Power = comm_msg_send[4];
	rank_sender = comm_msg_send[0];
	Source = rank_sender;

	// Verification de l'approbation ou non
	MPI_COMM_MSG_RECEIVER comm_msg_receiver;
	comm_msg_receiver = (IS(Tag, Not_Tag) || IS(rank_sender, Not_Source)) ? 0 : 1;

	if(mode == FIND)
	{
		// Communication FIND

			// Envoi de l approbation de requete de tache
		MPI_Send(&comm_msg_receiver, 1, MPI_INT, rank_sender, id, MPI_COMM_WORLD);
	
			// Attente de la selection ou pas
		MPI_COMM_MSG_SENDER_VALIDATION comm_msg_sender_validation;
		MPI_Recv(&comm_msg_sender_validation, 1, MPI_INT, rank_sender, id, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	
			// Fin communication
		if(comm_msg_sender_validation)
		{
				// Reception
			unsigned char *buffer = new unsigned char[(unsigned int) size];
			MPI_Recv(buffer, size, MPI_UNSIGNED_CHAR, rank_sender, id, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
			Msg.Message = ARRAY<unsigned char>((unsigned int) size, buffer);
			delete[] buffer;
			out = true;
		}
		else
		{
			out = false;
		}
	}
	else
	{
		// Communication POINT_TO_POINT
			// Fin Communication
		if(comm_msg_receiver)
		{
				// Reception
			unsigned char *buffer = new unsigned char[(unsigned int) size];
			MPI_Recv(buffer, size, MPI_UNSIGNED_CHAR, rank_sender, id, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
			Msg.Message = ARRAY<unsigned char>((unsigned int) size, buffer);
			delete[] buffer;
			out = true;
		}
		else
		{
			out = false;
		}
	}

	return out;
}

void MPI_RECEIVER::Set_Tag(const ARRAY<int>& tag)
{
	SET<int> tag_set = SET<int>(tag.SIZE(),tag.EXPORT());

	Not_Tag = SUB(Not_Tag, tag_set);
}

void MPI_RECEIVER::Set_Not_Tag(const ARRAY<int>& not_tag)
{
	Not_Tag = SET<int>(not_tag.SIZE(),not_tag.EXPORT());
}

void MPI_RECEIVER::Set_Source(const ARRAY<int>& source)
{
	SET<int> source_set = SET<int>(source.SIZE(),source.EXPORT());

	Not_Source = SUB(Not_Source, source_set);
}

void MPI_RECEIVER::Set_Not_Source(const ARRAY<int>& not_source)
{
	Not_Source = SET<int>(not_source.SIZE(),not_source.EXPORT());
}
