#include "tools.h"

ARRAY<double> BSpline_Linear(const ARRAY< ARRAY<double> > &D, const double &x, const unsigned int& n)
{
	// Population : Individus en ligne
	unsigned int k, N = D.SIZE(), ni;
	int i, j, l = (int) floor(x+FLT_EPSILON);
	double alpha_ki, u_i, u_inpk;
	ARRAY<double> d_ki, d_kmim, d_kmi;
	ARRAY< ARRAY< ARRAY<double> > > d(n+1);

	for(k=0;k<(n+1);k++)
	{
		d[k] = ARRAY< ARRAY<double> >(n+1);
	}

	for(i=(l - (int) n), ni=0;ni<=n;i++,ni++)
	{
		if(i<0)
			j = 0;
		else if(i>(N-1))
			j = (N-1);
		else
			j = i;
		d[0][ni] = D[j];
	}

	for(k=1;k<=n;k++)
	{
		for(i=(l - (int) (n-k)),ni=k;ni<=n;i++,ni++)
		{
			d_kmi = d[k-1][ni];
			d_kmim = d[k-1][ni-1];

			u_i = (double) i;
			u_inpk = (double) (i+(int)n+(int)1-(int)k);
			alpha_ki = (x - u_i) / (u_inpk - u_i);

			d[k][ni] = MULTIPLY(d_kmim, (1. - alpha_ki)) + MULTIPLY(d_kmi, alpha_ki);
		}
	}

	return d[n][n];
}

ARRAY<double> BSpline_Circular(const ARRAY< ARRAY<double> > &D, const double &x, const unsigned int& n)
{
	unsigned int k, N = D.SIZE(), ni;
	int i, j, l = (int) floor(x+FLT_EPSILON);
	double alpha_ki, u_i, u_inpk;
	ARRAY<double> d_kmim, d_kmi;
	ARRAY< ARRAY< ARRAY<double> > > d(n+1);

	for(k=0;k<(n+1);k++)
	{
		d[k] = ARRAY< ARRAY<double> >(n+1);
	}

	for(i=(l - (int) n), ni=0;ni<=n;i++,ni++)
	{
		if(i<0)
			j = N+i;
		else if(i>(N-1))
			j = (i-1)-(N-1);
		else
			j = i;
		d[0][ni] = D[j];
	}

	for(k=1;k<=n;k++)
	{
		for(i=(l - (int) (n-k)),ni=k;ni<=n;i++,ni++)
		{
			d_kmi = d[k-1][ni];
			d_kmim = d[k-1][ni-1];

			u_i = (double) i;
			u_inpk = (double) (i+(int)n+(int)1-(int)k);
			alpha_ki = (x - u_i) / (u_inpk - u_i);

			d[k][ni] = MULTIPLY(d_kmim, (1. - alpha_ki)) + MULTIPLY(d_kmi, alpha_ki);
		}
	}

	return d[n][n];
}

double Get_Triangle_Surface(const ARRAY<double>& p1, const ARRAY<double>& p2, const ARRAY<double>& p3)
{
	double out;
	ARRAY<double> a = p2-p1, b = p3-p1;

	out = NORM(VECT(a,b)) * 0.5;

	return out;
}

double Get_Connexe_Area_Surface(const ARRAY< ARRAY<double> >& pts)
{
	double out = 0;
	uint i;
	ARRAY<double> g(3,0.,0.,0.);

	for(i=0;i<pts.SIZE();i++)
	{
		g = g + pts[i];
	}
	g = MULTIPLY(g, 1. / (double) pts.SIZE());

	for(i=0;i<pts.SIZE();i++)
	{
		out += Get_Triangle_Surface(pts[i],pts[(i+1) % pts.SIZE()],g);
	}

	return out;
}

double Get_Connexe_Sliced_Polyedre_Volume(const ARRAY< ARRAY< ARRAY<double> > >& pts)
{
	double out = 0, thickness;
	uint i = 2;
	ARRAY<double> Z = VECT(pts[0][0] - pts[0][1], pts[0][0] - pts[0][2]);

	while(!((Z[0] > 1e-6) || (Z[1] > 1e-6) || (Z[2]< 1e-6)))
	{
		i++;
		Z = VECT(pts[0][0] - pts[0][1], pts[0][0] - pts[0][i]);
	}

	thickness = fabs(DOT(pts[0][0] - pts[1][0], NORMALIZE(Z)));

	for(i=0;i<(pts.SIZE()-1);i++)
	{
		out += thickness * Get_Connexe_Area_Surface(pts[i]);
	}

	return out;
}

double Get_Triedre_Volume(const ARRAY<double>& p1, const ARRAY<double>& p2, const ARRAY<double>& p3, const ARRAY<double>& p4)
{
	double out, base, h;

	base = Get_Triangle_Surface(p1,p2,p3);
	h = fabs(DOT(p1-p4, NORMALIZE(VECT(p1 - p2, p1 - p3))));

	out = base * h / 3.;

	return out;
}

#include <iostream>
using namespace std;

bool Is_Triedre_Inside(const ARRAY<double>& p1, const ARRAY<double>& p2, const ARRAY<double>& p3, const ARRAY<double>& p4, const ARRAY<double>& p)
{
	bool out = true;
	ARRAY<double> n;

// 	cout << p1 << "\t" << p2 << "\t" << p3 << "\t" << p4 << endl;
// 	cout << p << endl << endl;

	n = VECT(p2-p1,p3-p1);
	if(DOT(p4-p1,n)<0.)
		n = -n;

// 	cout << n << endl;

	if(DOT(p-p1,n)<0.)
	{
		out = false;
	}
	else
	{	
		n = VECT(p2-p1,p4-p1);
		if(DOT(p3-p1,n)<0.)
			n = -n;

// 		cout << n << endl;

		if(DOT(p-p1,n)<0.)
		{
			out = false;
		}
		else
		{	
			n = VECT(p3-p2,p4-p2);
			if(DOT(p1-p2,n)<0.)
				n = -n;

// 			cout << n << endl;

			if(DOT(p-p2,n)<0.)
			{
				out = false;
			}
			else
			{
				n = VECT(p1-p4,p3-p4);
				if(DOT(p2-p4,n)<0.)
					n = -n;

// 				cout << n << endl;

				if(DOT(p-p4,n)<0.)
				{
					out = false;
				}
			}
		}
	}

	return out;
}

double Get_8_Polyedre_Volume(const ARRAY< ARRAY< ARRAY<double> > >& pts)
{
	double out = 0.;

	out += Get_Triedre_Volume(pts[0][0], pts[1][0], pts[1][1], pts[1][3]);
	out += Get_Triedre_Volume(pts[0][0], pts[0][3], pts[1][1], pts[1][3]);
	out += Get_Triedre_Volume(pts[0][0], pts[0][1], pts[0][3], pts[1][1]);
	out += Get_Triedre_Volume(pts[0][2], pts[1][1], pts[1][2], pts[1][3]);
	out += Get_Triedre_Volume(pts[0][2], pts[0][3], pts[1][1], pts[1][3]);
	out += Get_Triedre_Volume(pts[0][1], pts[0][2], pts[0][3], pts[1][1]);

	return out;
}

bool Is_8_Polyedre_Inside(const ARRAY< ARRAY< ARRAY<double> > >& pts, const ARRAY<double>& p)
{
	bool out = false;

	if(Is_Triedre_Inside(pts[0][0], pts[1][0], pts[1][1], pts[1][3], p))
	{
		out = true;
	}
	else
	{
		if(Is_Triedre_Inside(pts[0][0], pts[0][3], pts[1][1], pts[1][3], p))
		{
			out = true;
		}
		else
		{
			if(Is_Triedre_Inside(pts[0][0], pts[0][1], pts[0][3], pts[1][1], p))
			{
				out = true;
			}
			else
			{
				if(Is_Triedre_Inside(pts[0][2], pts[1][1], pts[1][2], pts[1][3], p))
				{
					out = true;
				}
				else
				{
					if(Is_Triedre_Inside(pts[0][2], pts[0][3], pts[1][1], pts[1][3], p))
					{
						out = true;
					}
					else
					{
						if(Is_Triedre_Inside(pts[0][1], pts[0][2], pts[0][3], pts[1][1], p))
						{
							out = true;
						}
					}
				}
			}
		}
	}

	return out;
}

gsl_rng *GENERATOR;
	
void Start_Simulation(const int& seed)
{
	GENERATOR = gsl_rng_alloc(gsl_rng_taus);

	if(seed<0)
	{
		srand(time(NULL));
		gsl_rng_set(GENERATOR, (unsigned long) rand());
	}
	else
	{
		gsl_rng_set(GENERATOR, (unsigned long) seed);
	}
}

void End_Simulation(void)
{
	gsl_rng_free(GENERATOR);
}

double Uniform_Simulation(void)
{
	return gsl_rng_uniform_pos(GENERATOR);
}

void Fusion_Stat(const ARRAY<uint>& n, const ARRAY<double>& m, const ARRAY<double>& v, uint &N, double &M, double &V)
{
	unsigned int i, j;
	uint p = n.SIZE();

	// Nouvelle population
	N = 0;
	for(i=0;i<p;i++)
	{
		N += n[i];
	}

	// Nouvelle moyenne
	M = 0;
	for(i=0;i<p;i++)
	{
		M += (double) n[i] * m[i];
	}
	M /= (double) N;

	// Nouvelle variance
	if(N>1)
	{
		double V1, V2, V3;

		V1 = 0.;
		for(i=0;i<p;i++)
		{
			V1 += ((double) n[i] - 1.) * v[i];
		}

		V2 = 0.;
		for(i=0;i<p;i++)
		{
			V3 = 0.;
			for(j=0;j<p;j++)
			{
				V3 += (double) n[j] * (m[i] - m[j]);
			}
			V2 += (double) n[i] * V3 * V3;
		}
		V2 /= (double) N * (double) N;

		V = (V1 + V2) / ((double) N - 1.);
	}
	else
	{
		V = 0.;
	}
}

double MC_8_Polyedre_Integration(double (*func)(const ARRAY<double>&), const ARRAY< ARRAY< ARRAY<double> > >& shape, const double& error, const uint &Iter)
{
	// Monte-Carlo Integration in a 8 Polyedre
	double out;
	uint i, j;

	// Minimal Cube
	ARRAY< ARRAY<double> > bounds(2);

	bounds[0] = shape[0][0];
	bounds[1] = shape[0][0];

	for(i=0;i<shape.SIZE();i++)
	{
		for(j=0;j<shape[0].SIZE();j++)
		{
			bounds[0][0] = shape[i][j][0] < bounds[0][0] ? shape[i][j][0] : bounds[0][0];
			bounds[0][1] = shape[i][j][1] < bounds[0][1] ? shape[i][j][1] : bounds[0][1];
			bounds[0][2] = shape[i][j][2] < bounds[0][2] ? shape[i][j][2] : bounds[0][2];
			
			bounds[1][0] = shape[i][j][0] > bounds[1][0] ? shape[i][j][0] : bounds[1][0];
			bounds[1][1] = shape[i][j][1] > bounds[1][1] ? shape[i][j][1] : bounds[1][1];
			bounds[1][2] = shape[i][j][2] > bounds[1][2] ? shape[i][j][2] : bounds[1][2];
		}
	}

	double lx = bounds[1][0] - bounds[0][0], ly = bounds[1][1] - bounds[0][1], lz = bounds[1][2] - bounds[0][2], Vref = lx * ly * lz;

	// MC Integration
	uint N = 0, n = 0;
	double x, y, z, f, m = 0., v = 0., e = 1.;
	ARRAY<double> p;

	Start_Simulation();

	while((e > error) || (n<Iter))
	{
		x = bounds[0][0] + lx * Uniform_Simulation();
		y = bounds[0][1] + ly * Uniform_Simulation();
		z = bounds[0][2] + lz * Uniform_Simulation();

		p = ARRAY<double>(3, x, y, z);

		if(Is_8_Polyedre_Inside(shape, p))
		{
			f = func(p);

			Fusion_Stat(ARRAY<uint>(2,(uint) N, (uint) 1), ARRAY<double>(2,m,f), ARRAY<double>(2,v,0.), N, m, v);
			e = sqrt(fabs(v - m * m) / ((double) N * m * m));
		}

		n++;
	}

	End_Simulation();

	out = m * Vref * (double) N / (double) n;

	return out;
}
