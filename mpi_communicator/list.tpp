/*********************************************************************/
/*			      list_generic.h			     */
/*								     */
/*	Auteur 		: 	FLEUREAU Julien			     */
/* 	Description : 	Libraire Liste Chaînée			     */
/* 	Année		:	09/2005				     */
/*								     */
/*********************************************************************/

// CELL	
template<class T>
CELL<T>::CELL(void)
{
	Previous=NULL;
	Next=NULL;
}
	
template<class T>
CELL<T>::CELL(const T& data)
{
	Previous=NULL;
	Next=NULL;
	Data=data;
}

template<class T>
CELL<T>::CELL(const T& data, CELL *previous, CELL *next)
{
	Previous=previous;
	Next=next;
	Data=data;
}

template<class T>
CELL<T>::CELL(const CELL& cell)
{
	Previous=cell.Previous;
	Next=cell.Next;
	Data=cell.Data;
}

template<class T>
void CELL<T>::operator= (const CELL& cell)
{
	Previous=cell.Previous;
	Next=cell.Next;
	Data=cell.Data;
}

template<class T>
T& CELL<T>::DATA(void)
{
	return Data;
}

// LIST
template<class T>
LIST<T>::LIST(void)
{
	First=NULL;
	Current=NULL;
	Last=NULL;
}
	
template<class T>
LIST<T>::LIST(const T& data)
{
	CELL<T> *ptr=new CELL<T>(data);
	
	First=ptr;
	Current=ptr;
	Last=ptr;
}

template<class T>
LIST<T>::LIST(const unsigned int& l, T *array)
{
	unsigned int i;
	CELL<T> *ptr=new CELL<T>(array[0]), *ptr_aux;
	
	First=ptr;
	Current=ptr;
	
	for(i=1;i<l;i++)
	{
		ptr_aux=ptr;
		ptr=new CELL<T>(array[i],ptr_aux,NULL);
		(*ptr_aux).Next=ptr;
	}
	
	Last=ptr;
}

template<class T>
LIST<T>::LIST(const LIST& list)
{
	CELL<T> *ptr1, *ptr2=list.First;
	T aux;

	if(!list.EMPTY())
	{			
		First=new CELL<T>;
		aux=(*ptr2).DATA();
		(*First).DATA()=aux;
		ptr1=First;
		ptr2=(*ptr2).Next;
			
		while(ptr2!=NULL)
		{
			(*ptr1).Next=new CELL<T>;
			aux=(*ptr2).DATA();
				
			(*((*ptr1).Next)).Previous=ptr1;
			(*((*ptr1).Next)).DATA()=aux;
				
			ptr1=(*ptr1).Next;
			ptr2=(*ptr2).Next;
		}
			
		(*ptr1).Next=NULL;
		Current=First;
		Last=ptr1;
	}
	else
	{
		First=NULL;
		Current=NULL;
		Last=NULL;
	}
}
	
template<class T>
LIST<T>::~LIST(void)
{
	CELL<T> *ptr=Last, *ptr_aux;
	
	if(ptr!=NULL)
	{
		do
		{
			ptr_aux=(*ptr).Previous;
			delete ptr;
			ptr=ptr_aux;
		} while(ptr!=NULL);
	}
	
	First=NULL;
	Current=NULL;
	Last=NULL;
}

template<class T>
unsigned int LIST<T>::LEN(void) const
{
	unsigned int n=0;
	CELL<T> *ptr=First;
	
	while(ptr!=NULL)
	{
		n++;
		ptr=(*ptr).Next;
	}
	
	return n;
}

template<class T>
bool LIST<T>::EMPTY(void) const
{
	bool b;
	
	if(First==NULL)
	{
		b=true;
	}
	else
	{
		b=false;
	}
	
	return b;
}

template<class T>
bool LIST<T>::BOL(void) const
{
	bool b;
	
	if(First==Current)
	{
		b=true;
	}
	else
	{
		b=false;
	}
	
	return b;
}	

template<class T>
bool LIST<T>::EOL(void) const
{
	bool b;
	
	if(Last==Current)
	{
		b=true;
	}
	else
	{
		b=false;
	}
	
	return b;
}

template<class T>
void LIST<T>::BEGIN(void)
{
	Current=First;
}

template<class T>
void LIST<T>::END(void)
{
	Current=Last;
}
	
template<class T>
void LIST<T>::operator= (const LIST& list)
{
	CELL<T> *ptr1, *ptr2=list.First;
	T aux;
	
	if(this != &list)
	{
		(*this).~LIST();
		
		if(!list.EMPTY())
		{			
			First=new CELL<T>;
			aux=(*ptr2).DATA();
			(*First).DATA()=aux;
			ptr1=First;
			ptr2=(*ptr2).Next;
			
			while(ptr2!=NULL)
			{
				(*ptr1).Next=new CELL<T>;
				aux=(*ptr2).DATA();
				
				(*((*ptr1).Next)).Previous=ptr1;
				(*((*ptr1).Next)).DATA()=aux;
				
				ptr1=(*ptr1).Next;
				ptr2=(*ptr2).Next;
			}
			
			(*ptr1).Next=NULL;
			Current=First;
			Last=ptr1;
		}
	}
}

template<class T>
bool LIST<T>::operator== (const LIST& list)
{
	bool out = true;

	if(this != &list)
	{
		unsigned int i, s = LEN();

		if(s != list.LEN())
		{
			out = false;
		}
		else
		{
			CELL<T> *ptr1 = First, *ptr2 = list.First;

			while(ptr1!=NULL)
			{
				if(ptr1->Data != ptr2->Data)
				{
					out = false;
					break;
				}
				
				ptr1 = ptr1->Next;
				ptr2 = ptr2->Next;
			}
		}
	}

	return out;
}

template<class T>
void LIST<T>::operator++ (void)
{	
	if(!EOL())
	{
		Current=(*Current).Next;
	}
}
 	
template<class T>
void LIST<T>::operator-- (void)
{
	if(!BOL())
	{
		Current=(*Current).Previous;
	}
}
 	
template<class T>
LIST<T> LIST<T>::operator& (const LIST& list) const
{
	LIST l;
	CELL<T> *ptr1, *ptr2;
	T aux;
	
	if(!EMPTY())
	{
		l=(*this);
		ptr1=l.Last;
		ptr2=list.First;
		
		while(ptr2!=NULL)
		{
			(*ptr1).Next=new CELL<T>;
			aux=(*ptr2).DATA();
			
			(*((*ptr1).Next)).Previous=ptr1;
			(*((*ptr1).Next)).DATA()=aux;
			
			ptr1=(*ptr1).Next;
			ptr2=(*ptr2).Next;
		}
		
		(*ptr1).Next=NULL;
		l.Current=l.First;
		l.Last=ptr1;
	}
	else
	{
		l=list;
	}
		
	return l;
}
	
template<class T>
void LIST<T>::operator&= (const LIST& list)
{
	(*this)=((*this)&list);
}

template<class T>
T& LIST<T>::CURRENT(void) const
{
	return (*Current).DATA();
}
	
template<class T>
void LIST<T>::INSERT(const T& data)
{
	CELL<T> *ptr;
	
	ptr=new CELL<T>;
	
	(*ptr).DATA()=data;
	(*ptr).Next=Current;

	if(!EMPTY())
	{
		(*ptr).Previous=(*Current).Previous;
		(*Current).Previous=ptr;
	}
	else
	{
		(*ptr).Previous=NULL;
		Last=ptr;
	}	
		
	if(BOL())
	{
		First=ptr;
	}
	else
	{
		(*((*ptr).Previous)).Next=ptr;
	}
	
	Current=ptr;
}

template<class T>
void LIST<T>::ADD(const T& data)
{
	if(!EMPTY())
	{
		(*Last).Next = new CELL<T>(data, Last, NULL);
		Last= (*Last).Next;
	}
	else
	{
		First=new CELL<T>(data);
		Current=First;
		Last=First;
	}
}
	
template<class T>
void LIST<T>::DEL(void)
{
	CELL<T> *ptr;
	
	if(!EMPTY())
	{
		if(BOL())
		{
			First=(*Current).Next;
			if(!EOL())
			{
				(*((*Current).Next)).Previous=NULL;
			}
			else
			{
				Last=(*Current).Previous;
			}
		}
		else
		{
			(*((*Current).Previous)).Next=(*Current).Next;
			if(!EOL())
			{
				(*((*Current).Next)).Previous=(*Current).Previous;
			}
			else
			{
				Last=(*Current).Previous;
			}
		}		

		ptr= (*Current).Next != NULL ? (*Current).Next : (*Current).Previous;
		delete Current;
		Current= ptr;
	}
}

template<class T>
T *LIST<T>::EXPORT(void) const
{
	unsigned int i, size = LEN();
	CELL<T> *ptr=First;
	T *array;

	size = LEN();
	array = new T[size];

	for(i=0;i<size;i++)
	{
		array[i] = (*ptr).DATA();
		ptr = (*ptr).Next;
	}

	return array;
}

template<class T>
void LIST<T>::FLOW(ostream& os) const
{
	CELL<T> *ptr=First;
	
	while(ptr!=NULL)
	{
		os << (*ptr).DATA();
		 
		if(ptr!=Last)
		{
			os << " -> ";
		}
		
		ptr=(*ptr).Next;
	}
}

template<class T> 
ostream& operator<<(ostream& os, const LIST<T>& list)
{
	list.FLOW(os);
	
	return os;
}

template<class T>
T MIN(LIST<T>& list)
{
	T out = (T) 0;

	if(!(list.EMPTY()))
	{
		list.BEGIN();
		out = list.CURRENT();

		while(!(list.EOL()))
		{
			++list;
			out = (list.CURRENT() < out) ? list.CURRENT() : out;
		}
	}

	return out;
}

template<class T>
T MAX(LIST<T>& list)
{
	T out = (T) 0;

	if(!(list.EMPTY()))
	{
		list.BEGIN();
		out = list.CURRENT();

		while(!(list.EOL()))
		{
			++list;
			out = (list.CURRENT() > out) ? list.CURRENT() : out;
		}
	}

	return out;
}

// PILE (LIFO)
template<class T>
PILE<T>::PILE(void): LIST<T>()
{
}

template<class T>
void PILE<T>::PUSH(const T& data)
{
	(*this).BEGIN();
	(*this).INSERT(data);
}

template<class T>
T PILE<T>::POP(void)
{
	T data;

	(*this).BEGIN();
	data=(*this).CURRENT();
	(*this).DEL();

	return data;
}

// QUEUE (FIFO)
template<class T>
QUEUE<T>::QUEUE(void): LIST<T>()
{
}

template<class T>
void QUEUE<T>::PUSH(const T& data)
{
	(*this).ADD(data);
}

template<class T>
T QUEUE<T>::POP(void)
{
	T data;

	(*this).BEGIN();
	data=(*this).CURRENT();
	(*this).DEL();

	return data;
}

// SET
template<class T>
SET<T>::SET(void): LIST<T>()
{
}

template<class T>
SET<T>::SET(const SET& set): LIST<T>(set)
{
}

template<class T>
SET<T>::SET(const T& data): LIST<T>(data)
{
}

template<class T>
SET<T>::SET(const unsigned int& l, T *array): LIST<T>(l, array)
{
}

template<class T>
SET<T> UNION(SET<T> &f1, SET<T> &f2)
{
	if(f1.EMPTY() && f2.EMPTY())
	{
		return SET<T>();
	}
	else if(f1.EMPTY() ^ f2.EMPTY())
	{
		if(f1.EMPTY())
		{
			return f2;
		}
		else
		{
			return f1;
		}
	}
	else
	{
		LIST<T> out, *aux;
		T n, m;
		bool b1 = false, b2 = false;
		
		f1.BEGIN();
		f2.BEGIN();
		n = f1.CURRENT();
		m = f2.CURRENT();
		
		while(true)
		{
			if(m==n)
			{
				out.ADD(n);
				
				if(f1.EOL() || f2.EOL())
				{
					if(!(f1.EOL()))
					{
						++f1;
						n = f1.CURRENT();
						b1 = true;
					}
					
					if(!(f2.EOL()))
					{
						++f2;
						m = f2.CURRENT();
						b2 = true;
					}
					
					break;
				}
				else
				{			
					++f1;
					n = f1.CURRENT();
					++f2;
					m = f2.CURRENT();
				}
			}
			else if(n<m)
			{
				out.ADD(n);
				
				if(f1.EOL())
				{
					b2 = true;
					break;
				}
				
				++f1;
				n = f1.CURRENT();
			}
			else
			{
				out.ADD(m);
				
				if(f2.EOL())
				{
					b1 = true;
					break;
				}
				
				++f2;
				m = f2.CURRENT();
			}
		}

		if(b1 ^ b2)
		{
			aux = b1 ? &f1 : &f2;

			while(true)
			{
				out.ADD(aux->CURRENT());
				
				if(aux->EOL())
				{
					break;
				}
				else
				{
					++(*aux);
				}
			}
		}
		
		return out;
	}
}

template<class T>
SET<T> UNION(SET<T> &f1, const T &f2)
{
	SET<T> aux(f2);

	return UNION(f1, aux);
}

template<class T>
bool IS(const T& n, SET<T> &f)
{
	if(f.EMPTY())
	{
		return false;
	}
	else
	{
		T m;

		f.END();
		m = f.CURRENT();
		if(n>m)
		{
			return false;
		}
	
		f.BEGIN();
		
		while(true)
		{
			m = f.CURRENT();

			if(m>n)
			{
				return false;
			}

			if(m==n)
			{
				return true;
			}
			
			if(f.EOL())
			{
				return false;
			}
			else
			{
				++f;
			}
		}
	}
}

template<class T>
bool IS(SET<T> &f1, SET<T> &f2)
{
	bool out;

	if((f1.EMPTY()) || (f2.EMPTY()))
	{
		return false;
	}
	else
	{
		T n, m;

		f1.BEGIN();
		n = f1.CURRENT();
		f2.END();
		m = f2.CURRENT();
		if(m<n)
		{
			return false;
		}

		f1.END();
		n = f1.CURRENT();
		f2.BEGIN();
		m = f2.CURRENT();
		if(n<m)
		{
			return false;
		}
	
		f1.BEGIN();
		n = f1.CURRENT();
		
		while(true)
		{
			while((m>n) && (!(f1.EOL())))
			{
				++f1;
				n = f1.CURRENT();
			}

			if((f1.EOL()) && (n<m))
			{
				return false;
			}
			else
			{
				if(m==n)
				{
					return true;
				}
				else
				{
					while((n>m) && (!(f2.EOL())))
					{
						++f2;
						m = f2.CURRENT();
					}

					if((f2.EOL()) && (m<n))
					{
						return false;
					}
					else
					{
						if(m==n)
						{
							return true;
						}
					}
				}
			}
			
			if(f1.EOL() && f2.EOL())
			{
				return false;
			}
		}
	}
}

template<class T>
SET<T> INTER(SET<T> &f1, SET<T> &f2)
{
	if((f1.EMPTY()) || (f2.EMPTY()))
	{
		return SET<T>();
	}
	else
	{
		SET<T> out;
		
		T n, m;

		f1.BEGIN();
		n = f1.CURRENT();
		f2.END();
		m = f2.CURRENT();
		if(m<n)
		{
			return out;
		}

		f1.END();
		n = f1.CURRENT();
		f2.BEGIN();
		m = f2.CURRENT();
		if(n<m)
		{
			return out;
		}
	
		f1.BEGIN();
		n = f1.CURRENT();
		
		while(true)
		{
			while((m>n) && (!(f1.EOL())))
			{
				++f1;
				n = f1.CURRENT();
			}

			if((f1.EOL()) && (n<m))
			{
				return out;
			}
			else
			{
				if(m==n)
				{
					out.ADD(m);

					if(f2.EOL())
					{
						return out;
					}
					else
					{
						++f2;
						m = f2.CURRENT();
					}
				}
				else
				{
					while((n>m) && (!(f2.EOL())))
					{
						++f2;
						m = f2.CURRENT();
					}

					if((f2.EOL()) && (m<n))
					{
						return out;
					}
					else
					{
						if(m==n)
						{
							out.ADD(m);

							if(f2.EOL())
							{
								return out;
							}
							else
							{
								++f2;
								m = f2.CURRENT();
							}
						}
					}
				}
			}
			
			if(f1.EOL() && f2.EOL())
			{
				return false;
			}
		}
	}
}


template<class T>
bool INCLUDED(SET<T> &f1, SET<T>& f2)
{
	return (INTER(f1,f2) == f1);
}

template<class T>
SET<T> SUB(SET<T> &f1, SET<T> &f2)
{

	if((f1.EMPTY()) || (f2.EMPTY()))
	{
		return f1;
	}
	else
	{	
		T n, m;

		f1.BEGIN();
		n = f1.CURRENT();
		f2.END();
		m = f2.CURRENT();
		if(m<n)
		{
			return f1;
		}

		f1.END();
		n = f1.CURRENT();
		f2.BEGIN();
		m = f2.CURRENT();
		if(n<m)
		{
			return f1;
		}

		SET<T> out;
	
		f1.BEGIN();
		n = f1.CURRENT();
		
		while(true)
		{
			while(m>n)
			{
				out.ADD(n);

				if(f1.EOL())
				{
					return out;
				}
				else
				{
					++f1;
					n = f1.CURRENT();
				}
			}

			while(m==n)
			{
				if(f1.EOL())
				{
					return out;
				}
				else if(f2.EOL())
				{
					while(!(f1.EOL()))
					{
						++f1;
						n = f1.CURRENT();
						out.ADD(n);
					}

					return out;
				}
				else
				{
					++f1;
					++f2;
					n = f1.CURRENT();
					m = f2.CURRENT();
				}
			}

			while(n>m)
			{
				if(f2.EOL())
				{
					out.ADD(n);
					
					while(!(f1.EOL()))
					{
						++f1;
						n = f1.CURRENT();
						out.ADD(n);
					}

					return out;
				}
				else
				{
					++f2;
					m = f2.CURRENT();
				}
			}
		}
	}
}

template<class T>
unsigned int CARD(SET<T> &f)
{
	return f.LEN();
}
