// Datei:   TC_tools_fast
// Datum:   05.08.2016
// Autor:   JT
// Bezug:   Tree_Code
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


//===========================================================================================================
// right-hand-sids for rk4step, rk4step and tracer für einzelnen Teilchen; MonteCArlo Methoden für QED Regime
//===========================================================================================================
void rhs(const Array<double,1>& y, Array<double,1>& k, const double t);

void rk4step(const Array<double,1>& y0, Array<double,1>& y1, const double t, const double dt, const int l, const double ax, const int e_max, const int num_proc);

void calc_WW(Array<double,1>& k0, const Array<double,1>& y0, const Array<int,2>& E, const int l, const int num_proc);

void sort_E(const Array<double,1>& y0, Array<int,2>& E, const int l, const double ax, const int e_max, const int num_proc);