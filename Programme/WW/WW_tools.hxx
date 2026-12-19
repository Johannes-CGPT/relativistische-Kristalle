// Datei:   WW_tools
// Datum:   30.07.2013
// Autor:   JT
// Bezug:   WW_int
//
// zuletzt geändert: 
//=================================================================================
#pragma warning( push ) 
#pragma warning( disable : 4800 ) 
#pragma warning( disable : 4805 ) 
#include <blitz/array.h>
#pragma warning( pop )

#include <string>
#include <sstream> 
#include <fstream>
#include <cmath>
#include <omp.h>

using namespace blitz;

//======================
// Allgemeine Funktionen
//======================
double gamma (const Array<double,1>& P);

double minimum(const double x, const double y);

double maximum(const double x, const double y);

double sign(const double f);

double Round(double Zahl, int Stellen) ;

double SP( const Array<double,1>& A, const Array<double,1>& B);

void VP( const Array<double,1>& A, const Array<double,1>& B, const Array<double,1>& AxB);

double norm( const Array<double,1>& Vec);

string Int2String ( const int number );

string Double2String ( const double number );

double char2double ( const char *p );

int char2int ( const char *p );

Array<double,1> VECabs( const Array<double,1>& Vec );

double mean_dist( const Array<double,1>& y0, const int l, const int N, const int num_proc );

double diameter( const Array<double,1>& y0, const int l, const int N, const int num_proc );

int num_shift( const Array<double,1>& y0, const Array<double,1>& y1, const double mean );

int filament( const Array<double,1>& y0, const int l, const int N, const int num_proc, Array<double,2>& STRUC );


//===========================================================================================================
// right-hand-sids for rk4step, rk4step and tracer für einzelnen Teilchen; MonteCArlo Methoden für QED Regime
//===========================================================================================================
void rhs(const Array<double,1>& y, const Array<int,1>& NO, Array<double,1>& k, const double t, const double V, const double q);

void rhs_2D(const Array<double,1>& y, const Array<int,1>& NO, Array<double,1>& k, const double t, const double V, const double q);

void rk4step(const Array<double,1>& y0, Array<double,1>& y1, Array<int,1>& NO, const double t, const double dt, const double R, const double V, const double q, const double R2, const double lambda_WW, 
				const int l, const int WW, const int num_proc);

void rk4step_2D(const Array<double,1>& y0, Array<double,1>& y1, Array<int,1>& NO, const double t, const double dt, const double R, const double V, const double q, const double R2, const double lambda_WW, 
				const int l, const int WW, const int num_proc);

double calc_H(const Array<double,1>& y0, const int WW, const int num_proc, const int l, const double V, const double Lambda_WW, const double R);

void calc_WW(Array<double,1>& k0, const Array<int,1>& NO, const Array<double,1>& y0, const int l, const int num_proc);

void grad_H(Array<double,1>& k0, const Array<double,1>& y0, const int l, const int num_proc);

double grad_H_sep(Array<double,1>& k0, const Array<double,1>& y0, const int l, const int num_proc, Array<double,1>& dt);

double calc_dt(const Array<double,1>& y0, const int l, const int num_proc, Array<double,1>& dt);
