/*********************************************************************/
/*			  array_generic.cpp			     */
/*								     */
/*	Auteur 		: 	FLEUREAU Julien			     */
/* 	Description : 	Gestion des tableaux			     */
/* 	Année		:	12/2005				     */
/*								     */
/*********************************************************************/

// Class
template<class T>
ARRAY<T>::ARRAY(void)
{
	Size=0;
	Data=NULL;
}	
	
template<class T>
ARRAY<T>::ARRAY(const unsigned int& size)
{
	Size=size;
	Data=new T[size];
}
	
template<class T>
ARRAY<T>::ARRAY(const unsigned int& size, const T& t)
{
	unsigned int i;
	
	Size=size;
	Data=new T[size];
	
	for(i=0;i<size;i++)
	{
		Data[i]=t;
	}
}
	
template<class T>
ARRAY<T>::ARRAY(const unsigned int& size, T *array)
{
	unsigned int i;
	
	Size = size;
	Data = new T[size];
	
	for(i=0;i<size;i++)
	{
		Data[i]=array[i];
	}
}

template<class T>
ARRAY<T>::ARRAY(const unsigned int& size, T first, T second, ...)
{
	unsigned int i;
	va_list ap;
	
	Size=size;
	Data=new T[size];

	Data[0]=first;
	va_start(ap, second);
	Data[1]=second;
	for(i=2;i<size;i++)
	{
		Data[i]=va_arg(ap, T);
	}
	va_end(ap);
}

template<class T>
ARRAY<T>::ARRAY(const ARRAY& array)
{
	unsigned int i;
	
	Size=array.Size;
	Data= new T[Size];
	
	for(i=0;i<Size;i++)
	{
		Data[i]=array.Data[i];
	}
}

template<class T>
ARRAY<T>::~ARRAY(void)
{
	delete[] Data;
}
	
template<class T>
T& ARRAY<T>::operator[] (const unsigned int& i) const
{
	return Data[i];
}
	
template<class T>
void ARRAY<T>::operator= (const ARRAY& array)
{
	unsigned int i;
	
	if(this != &array)
	{
		if(Size!=array.Size)
		{
			delete[] Data;
			Size=array.Size;
			Data= new T[Size];
		}
		
		for(i=0;i<Size;i++)
		{
			Data[i]=array.Data[i];
		}
	}
}
	
template<class T>
ARRAY<T> ARRAY<T>::operator- () const
{
	unsigned int i;
	ARRAY<T> out(Size);
	
	for(i=0;i<Size;i++)
	{
		out[i] = -(*this)[i];
	}
	
	return out;
}
	
template<class T>
unsigned int ARRAY<T>::SIZE(void) const
{
	return Size;
}

template<class T>
ARRAY<T> ARRAY<T>::EXTRACT(const unsigned int& i1, const unsigned int& i2) const
{
	uint i, j;
	ARRAY<T> out(i2-i1+1);

	for(i=0,j=i1;i<out.SIZE();i++,j++)
	{
		out[i] = (*this)[j];
	}

	return out;
}

template<class T>
T *ARRAY<T>::EXPORT(void) const
{
	return Data;
}
	
template<class T>
void ARRAY<T>::FLOW(ostream& os) const
{
	unsigned int i;
	
	for(i=0;i<Size;i++)
	{
		os << Data[i] ;
		
		if(i!=(Size-1))
		{
			os << " ; ";
		}
	}
}

// Display
template<class T>
ostream& operator<<(ostream& os, const ARRAY<T>& array)
{
	array.FLOW(os);
	
	return os;
}

// Operations
template<class T>
ARRAY<T> operator+ (const ARRAY<T>& array1, const ARRAY<T>& array2)
{
	unsigned int i;
	ARRAY<T> out(array1.SIZE());
	
	for(i=0;i<out.SIZE();i++)
	{
		out[i]= array1[i] + array2[i];
	}
	
	return out;
}

template<class T>
ARRAY<T> operator- (const ARRAY<T>& array1, const ARRAY<T>& array2)
{
	unsigned int i;
	ARRAY<T> out(array1.SIZE());
	
	for(i=0;i<out.SIZE();i++)
	{
		out[i]= array1[i] - array2[i];
	}
	
	return out;
}

template<class T>
ARRAY<T> operator* (const ARRAY<T>& array1, const ARRAY<T>& array2)
{
	unsigned int i;
	ARRAY<T> out(array1.SIZE());
	
	for(i=0;i<out.SIZE();i++)
	{
		out[i]= array1[i] * array2[i];
	}
	
	return out;
}

template<class T> 
ARRAY<T> MULTIPLY(const ARRAY<T>& array, const T& t)
{
	unsigned int i;
	ARRAY<T> out(array.SIZE());
	
	for(i=0;i<out.SIZE();i++)
	{
		out[i]= array[i] * t;
	}
	
	return out;
}

// Geometry
template<class T> 
T DOT(const ARRAY<T>& array1, const ARRAY<T>& array2)
{
	unsigned int i;
	T out = (T) 0;
	
	for(i=0;i<array1.SIZE();i++)
	{
		out += array1[i] * array2[i];
	}
	
	return out;
}

template<class T>
ARRAY<T> VECT(const ARRAY<T>& array1, const ARRAY<T>& array2)
{
	ARRAY<T> out(array1.SIZE());

	out[0] = array1[1] * array2[2] - array1[2] * array2[1];
	out[1] = array1[2] * array2[0] - array1[0] * array2[2];
	out[2] = array1[0] * array2[1] - array1[1] * array2[0];

	return out;
}

template<class T>
ARRAY<T> NORMALIZE(const ARRAY<T>& array)
{
	return MULTIPLY(array, 1./ sqrt( DOT(array, array) ) );
}

template<class T>
double NORM(const ARRAY<T>& array)
{
	return sqrt((double) DOT(array,array));
}

// Sorting
template<class T> 
void SWAP(ARRAY<T>& vector, const unsigned int& i, const unsigned int& j, ARRAY<unsigned int> *order)
{
	unsigned int k;
	T aux;

	aux = vector[i];
	vector[i] = vector[j];
	vector[j] = aux;

	if(order!=NULL)
	{
		k = (*order)[i];
		(*order)[i] = (*order)[j];
		(*order)[j] = k;
	}
}

template<class T> 
void QUICK_SORT(ARRAY<T>& a, const unsigned int& l, const unsigned int& r, ARRAY<unsigned int> *order)
{
	unsigned int M = 4, i, j;
	T v;

	if ((r-l)>M) 
	{ 
		i=(r+l)/2;
		if (a[l]>a[i]) SWAP(a, l, i, order);
		if (a[l]>a[r]) SWAP(a, l, r, order);
		if (a[i]>a[r]) SWAP(a, i, r, order);
	
		j = r-1;
		SWAP(a,i,j,order);
		i = l;
		v = a[j];
		while(true)
		{
			while(a[++i]<v);
			while(a[--j]>v);
			if (j<i) break;
			SWAP(a, i, j, order);
		}

		SWAP(a, i, r-1, order);
		QUICK_SORT(a, l, j, order); 
		QUICK_SORT(a, i+1, r, order);
	}
}

template<class T> 
void INSERTION_SORT(ARRAY<T>& a, const unsigned int& lo0, const unsigned int& hi0, ARRAY<unsigned int> *order)
{ 
	int i, j, k;
	T v; 

	for (i=lo0+1;i<=hi0;i++) 
	{ 
		v = a[i];
		j = i;
		if(order!=NULL)
		{
			k = (*order)[i];
		}
		while((j>lo0)&&(a[j-1]>v)) 
		{
			if(order!=NULL)
			{ 
				(*order)[j]=(*order)[j-1];
			}
			a[j] = a[j-1];
			j--; 
		}
		if(order!=NULL)
		{
			(*order)[j] = k; 
		}
		a[j] = v;
	}
}

template<class T>
ARRAY<T> SORT(const ARRAY<T>& vector, ARRAY<unsigned int> *order)
{
	ARRAY<T> out = vector;
	unsigned int i, left=0, right=vector.SIZE()-1;

	if(order!=NULL)
	{
		(*order) = ARRAY<unsigned int>(vector.SIZE());
		for(i=0;i<vector.SIZE();i++)
		{
			(*order)[i] = i;
		}
	}

	QUICK_SORT(out, left, right, order);
	INSERTION_SORT(out,0,vector.SIZE()-1, order);

	return out;
}

// Statistics
template<class T>
T AVERAGE(const ARRAY<T>& array)
{
	unsigned int i;
	T out = (T) 0;

	for(i=0;i<array.SIZE();i++)
	{
		out += array[i];
	}

	out /= (T) array.SIZE();

	return out;
}

template<class T>
T STD(const ARRAY<T>& array)
{
	unsigned int i;
	T out = (T) 0, m = AVERAGE(array), aux;

	for(i=0;i<array.SIZE();i++)
	{
		aux = array[i] - m;
		out += (aux * aux);
	}

	out /= (T) array.SIZE();
	out = sqrt((double) out);

	return out;
}

template<class T>
T SUM(const ARRAY<T>& array)
{
	T out = (T) 0;
	uint i;
	
	for(i=0;i<array.SIZE();i++)
	{
		out += array[i];
	}

	return out;
}

template<class T>
T MEDIAN(const ARRAY<T>& array)
{
	ARRAY<T> aux = SORT(array);
	unsigned int i = (unsigned int) floor(0.5 * (double) (array.SIZE()-1));

	return array[i];
}

template<class T> 
T MAX(const ARRAY<T>& tensor, unsigned int *imax)
{
	unsigned int i;
	T out;

	if(tensor.SIZE())
	{
		out=tensor[0];
		if(imax!=NULL)
		{
			(*imax)=0;
		}	
	}

	for(i=1;i<tensor.SIZE();i++)
	{
		if(tensor[i]>out)
		{
			out=tensor[i];
			if(imax!=NULL)
			{
				(*imax)=i;
			}
		}
	}

	return out;
}

template<class T> 
T MIN(const ARRAY<T>& tensor, unsigned int *imin)
{
	unsigned int i;
	T out;

	if(tensor.SIZE())
	{
		out=tensor[0];
		if(imin!=NULL)
		{
			(*imin)=0;
		}	
	}

	for(i=1;i<tensor.SIZE();i++)
	{
		if(tensor[i]<out)
		{
			out=tensor[i];
			if(imin!=NULL)
			{
				(*imin)=i;
			}
		}
	}

	return out;
}
