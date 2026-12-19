#define NAME "Min2d_Dyn2d.cxx"
#define DATUM "07.10.2013"
//#define BZ_THREADSAFE
//==================================================================
//		Zu weiteren Details siehe :::
//
// Beschreibung:
//		Erst wird ein stationärer Zustand erzeugt. Dann wird eine Dynamische 2D-Simulation laufen gelassen.
//
//		Ein-/ Ausgabe
//		-------------
//		Es wird ein ini.file aus Matlab oder einer Shell eingelesen.
//		Es wird für jedes Teilchen eine eigene Trajektorie-Dateien angelegt.
//		Die Dateien werden alle in einem Ordner gespeichert.
//
//
//			durch einen rungeKutta 4.Ordnung im Gradientenmodel gelöst. Etwaige Strahlungsterme werden der rechten Seite hinzu gefügt.
//
// Anmerkung: 
//
// Eingebundene Dateien
//			WW_tools.hxx
//
// Autor:       JT
// 
// Zuletzt geändert am:
//
// TODO:
//==================================================================
#define _USE_MATH_DEFINES

#pragma warning( push ) 
#pragma warning( disable : 4800 ) 
#pragma warning( disable : 4805 ) 
#include <blitz/array.h>
#pragma warning( pop )

#include <string>
#include <sstream> 
#include <fstream>
#include <cmath>

#include <random>

#include <stdio.h>
#include <omp.h>
#include <time.h>

#include "WW_tools.hxx"

using namespace blitz;


int main( const int argc, const char* argv[] )
{
	int num_proc = 8;
	Range all = Range::all();
	


	// Argumente aus ini.file übernehmen
	//==================================
	int in = 1;
	ifstream indata;
	Array<double, 1>  num(17);

	indata.open(argv[1]);
	if(!indata) 
	{
	  cerr << "Error: input-file could not be read." << endl;
	  exit(1);
	}
	indata >> num(0);
	while ( !indata.eof() )
	{
		indata >> num(in);
		in++;
	}


	// allgemeine Start-Parameter
	//===========================
	double E		= num(0);
	double LL		= num(1);
	double a0		= num(2);

	double gammab	= num(3);
	double Var		= num(4);
	double p_perp	= num(5);
	double xi		= num(6);
	
	int N			= int(num(7));
	int l			= 6*N-1;
	
	int sim			= int(num(8));
	int N_iter		= int(num(9));
	int N_out		= int(num(10));
	int WW			= int(num(11));	// WW==0 > keine WW | WW==1 > WW aktiv
	int optimum		= int(num(12));	// optimum == 0 > Optimierung von r
									// optimum == 1 > Optimierung von p
									// optimum == 1 > Optimierung von r und p
	double dt0		= num(13);
	double dt_dyn	= num(14);
	double dyn_end	= num(15);
	double dyn_out	= num(16);
	
	

	// Berechnung aller anderen Paramter
	//==================================
	double c	= 3.0e8;								       //Lichtgeschw.[m/s]

	double I	= 2.74e10*(a0/LL)*(a0/LL);			//[W/m^2], LL[m]
	double R	= pow( E*c/(M_PI*I), 1.0/3.0 );		//[W/m^2], E[J], c[m], R[m]
	double n_p	= 0.19*0.19*(a0*LL*LL)/(R*R);

	double tau	= R/c;
	double R0	= 0.19*2*M_PI*sqrt(a0);
	double R2	= R0*R0;
	double rho  = sqrt(R2 - xi*xi);
	double P	= E/tau;

	double Emono	= 5.15e-9*c*tau/LL*sqrt(P);
	double gamma0	= 1.0/(R0*R0)*(sqrt(1.0 + R0*R0*R0*R0/4.0 + 2.0*R0*R0*Emono*2000.0)-1.0);
		   gammab	*= gamma0/100.0;
	double V		= sqrt(1.0-1.0/(gamma0*gamma0));

	double Omega		= 0.0024*sqrt(n_p)/(LL*1.0e9);
	double Lambda_WW	= 0.5*Omega/137.0; // die 1/2 kommt aus den Formeln
			
	Array<double, 1>	y0(6*N), k0(6*N), y1(6*N);
	Array<int, 1>		NO(6*N);

	std::tr1::mt19937 eng;  // a core engine class 

	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
	out_file.open(LogFileName.c_str(), ios::out);
	

	// Startvertilungen
	//==================
	double	EW	= sqrt(gammab*gammab-1);		// Mittelwert der Impuslverteilung
			Var	*= EW/100.0;					// Varianz der Impulsverteilung
				
	std::tr1::normal_distribution<double>	normal_gen(EW, sqrt(Var));
    std::tr1::uniform_real<double>			uniform_gen1(0,2.0*M_PI);
	std::tr1::uniform_real<double>			uniform_gen2(0,rho);
	std::tr1::uniform_real<double>			uniform_gen3(0,p_perp/100.0);

	for (int i=0; i<=l; i+=6)
	{
		double x1 = uniform_gen1(eng);
		double x2 = uniform_gen2(eng);
		double x3 = uniform_gen3(eng);

		double p0		= normal_gen(eng);

		y0(i+0) = p0*sqrt(1.0-x3*x3);
		y0(i+1) = p0*x3*cos(x1);
		y0(i+2) = p0*x3*sin(x1);

		y0(i+3) = xi;
		y0(i+4) = x2*sin(x1);
		y0(i+5) = x2*cos(x1);
	}
	k0 = 0.0;
	
	double t = 0.0;
	double H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

	out_file << t << " " << H << " ";
	for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	{
		out_file << y0(i) << " ";
	}
	out_file << endl;
		

	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt - stationärer Teil
	//==========================================================================
	double dt_out	= N_out*dt0;
	double t_out	= dt_out;
	double t_end	= N_iter*dt0;
	double dt		= dt0;

	R = R0;
	while ( t < t_end )
	{
		k0 = 0.0;
		NO = 0;
				
		if ( WW == 1 )	grad_H(k0, y0, l, num_proc);
		k0 *= Lambda_WW;

		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
		{
			double g = gamma(y0(Range(i+0,i+2)));
			
			k0(i+0) = 0.0;							// fällt weg wegen 2D
			k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
			k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
			k0(i+3)  = 0.0;							// fällt weg wegen 2D
			k0(i+4) += y0(i+1)/g;
			k0(i+5) += y0(i+2)/g;
		}

		switch ( optimum )
		{
		case 0: 		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i+3,i+5))	-= k0(Range(i,i+2))*dt;
						}
						break;
		case 1:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i,i+2))	-= k0(Range(i+3,i+5))*dt;
						}
						break;
		case 2:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i,i+2))	-= k0(Range(i+3,i+5))*dt;
							y0(Range(i+3,i+5))	-= k0(Range(i,i+2))*dt;
						}
		}

		t  += dt;
		R   = R0;
							
		if ( t >= t_out )
		{
			cout << t << endl;
			H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R);

			out_file << t << " " << H << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
			{
				out_file << y0(i) << " ";
			}
			out_file << endl;
						
			t_out += dt_out;
		}
	}
	out_file.close();


	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt - dynamischer Teil
	//==========================================================================
	LogFileName = Int2String(sim) + "_dyn.dat";
	out_file.open(LogFileName.c_str(), ios::out);
	
	t = 0.0;
	H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

	out_file << t << " " << H << " ";
	for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	{
		out_file << y0(i) << " ";
	}
	out_file << endl;

	dt_out	= dyn_out;
	t_out	= dt_out;
	t_end	= dyn_end;
	dt		= dt_dyn;

	R = R0;
	int q = -1;	
	while ( t < t_end )
	{				
		rk4step_2D(y0, y1, NO, t, dt, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
		swap(y0, y1);
		t += dt;
		R   = R0;
							
		if ( t >= t_out )
		{
			cout << t << endl;
			H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R);

			out_file << t << " " << H << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
			{
				out_file << y0(i) << " ";
			}
			out_file << endl;
						
			t_out += dt_out;
		}
	}
	out_file.close();
	
	
	return(0);
}

