#ifndef LIST_H__INCLUDED
#define LIST_H__INCLUDED

#include <ostream>
using namespace std;

// #DEFINE	
template<class T> class CELL;
template<class T> class LIST;
template<class T> class PILE;
template<class T> class QUEUE;
template<class T> class SET;

// HEADER
template<class T>
class CELL
{
friend class LIST<T>;
private:
	T Data;
	CELL *Previous;
	CELL *Next;
public:
	CELL(void);
	CELL(const T& data);
	CELL(const T& data, CELL *previous, CELL *next);
	CELL(const CELL& cell);
	void operator= (const CELL& cell);
	T& DATA(void);
};

template<class T>
class LIST
{
protected:
	CELL<T> *First;
	CELL<T> *Current;
	CELL<T> *Last;
public:
	LIST(void);
	LIST(const T& data);
	LIST(const unsigned int& l, T *array);
	LIST(const LIST& list);
	~LIST(void);
	unsigned int LEN(void) const;
	bool EMPTY(void) const;
	bool BOL(void) const;
	bool EOL(void) const;
	void BEGIN(void);
	void END(void);
	void operator= (const LIST& list);
	bool operator== (const LIST& list);
	void operator++ (void);
 	void operator-- (void);
 	LIST operator& (const LIST& list) const;
	void operator&= (const LIST& list);
	T& CURRENT(void) const;
	void INSERT(const T& data);
	void ADD(const T& data);
	void DEL(void);
	T *EXPORT(void) const;
	void FLOW(ostream& os) const;
};

template<class T> ostream& operator<<(ostream& os, const LIST<T>& list);
template<class T> T MIN(LIST<T>& list);
template<class T> T MAX(LIST<T>& list);

template<class T>
class PILE: public LIST<T>
{
public:
	PILE(void);
	void PUSH(const T& data);
	T POP(void);
};

template<class T>
class QUEUE: public LIST<T>
{
public:
	QUEUE(void);
	void PUSH(const T& data);
	T POP(void);
};

template<class T>
class SET: public LIST<T>
{
public:
	SET(void);
	SET(const SET& set);
	SET(const T& data);
	SET(const unsigned int& l, T *array);
};

template<class T> SET<T> UNION(SET<T> &f1, SET<T> &f2);
template<class T> SET<T> UNION(SET<T> &f1, const T &f2);
template<class T> bool IS(const T& n, SET<T> &f);
template<class T> bool IS(SET<T> &f1, SET<T> &f2);
template<class T> SET<T> INTER(SET<T> &f1, SET<T> &f2);
template<class T> bool INCLUDED(SET<T> &f1, SET<T>& f2);
template<class T> SET<T> SUB(SET<T> &f1, SET<T> &f2);
template<class T> unsigned int CARD(SET<T> &f);

// IMPLEMENTATION
#include "list.tpp"

#endif
