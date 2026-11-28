#ifndef ARRAY_H__INCLUDED
#define ARRAY_H__INCLUDED

// #INCLUDE
#include <stdarg.h>
#include <math.h>
#include <ostream>

using namespace std;

// #DEFINE

// HEADER
template<class T>
class ARRAY
{
protected:
	unsigned int Size;
	T *Data;
public:
	ARRAY(void);
	ARRAY(const unsigned int& size);
	ARRAY(const unsigned int& size, const T& t);
	ARRAY(const unsigned int& size, T *array);
	ARRAY(const unsigned int& size, T first, T second, ...);
	ARRAY(const ARRAY& array);
	~ARRAY(void);
	T& operator[] (const unsigned int& i) const;
	void operator= (const ARRAY& array);
	ARRAY operator- () const;
	unsigned int SIZE(void) const;
	ARRAY EXTRACT(const unsigned int& i1, const unsigned int& i2) const;
	T *EXPORT(void) const;
	void FLOW(ostream& os) const;
};

// Display
template<class T> ostream& operator<<(ostream& os, const ARRAY<T>& array);

// Operations
template<class T> ARRAY<T> operator+ (const ARRAY<T>& array1, const ARRAY<T>& array2);
template<class T> ARRAY<T> operator- (const ARRAY<T>& array1, const ARRAY<T>& array2);
template<class T> ARRAY<T> operator* (const ARRAY<T>& array1, const ARRAY<T>& array2);
template<class T> ARRAY<T> MULTIPLY(const ARRAY<T>& array, const T& t);

// Geometry
template<class T> T DOT(const ARRAY<T>& array1, const ARRAY<T>& array2);
template<class T> ARRAY<T> VECT(const ARRAY<T>& array1, const ARRAY<T>& array2);
template<class T> ARRAY<T> NORMALIZE(const ARRAY<T>& array);
template<class T> double NORM(const ARRAY<T>& array);

// Sorting
template<class T> void SWAP(ARRAY<T>& vector, const unsigned int& i, const unsigned int& j, ARRAY<unsigned int> *order);
template<class T> void QUICK_SORT(ARRAY<T>& a, const unsigned int& l, const unsigned int& r, ARRAY<unsigned int> *order);
template<class T> void INSERTION_SORT(ARRAY<T>& a, const unsigned int& lo0, const unsigned int& hi0, ARRAY<unsigned int> *order);
template<class T> ARRAY<T> SORT(const ARRAY<T>& vector, ARRAY<unsigned int> *order=NULL);

// Statistics
template<class T> T AVERAGE(const ARRAY<T>& array);
template<class T> T STD(const ARRAY<T>& array);
template<class T> T SUM(const ARRAY<T>& array);
template<class T> T MEDIAN(const ARRAY<T>& array);
template<class T> T MIN(const ARRAY<T>& tensor, unsigned int *imin = NULL);
template<class T> T MAX(const ARRAY<T>& tensor, unsigned int *imax = NULL);

// IMPLEMENTATION
#include "array.tpp"
	
#endif
