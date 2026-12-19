#define NAME "H_min_2D_sep.cxx"
#define DATUM "23.12.2013"
//#define BZ_THREADSAFE
//==================================================================
// Beschreibung:

//		Ein-/ Ausgabe
//		-------------
//		Es wird ein ini.file aus Matlab oder einer Shell eingelesen.
//		Es wird tau_Laser = R0/c für eine runde Bubble angenommen.
//		Es werden alle Teilchendaten in ein file geschrieben.
//
//		Das numerische Verfahren
//		------------------------
//		Die Bewegungsgleichungen werden NICHT gelöst, denn das hier ist eine NICHT kinetische Simulation.
//		Es werden zwei verschiedene Gradienten Verfahern angewandt.
//		Im ersten Gradientenverfahren wird grad H mit der Schrittweite dts multipliziert und in den Algorithmus
//
//			r_(i+1) = r_i - grad_r H * dt
//			p_(i+1) = p_i - grad_p H * dt
//
//		eingesetzt. Der Gradient wird dabei aber nur in den y- und z-Komponenten der Vektoren genommen. Die Schrittweite hängt primär von grad H_ww ab und divergiert für kleine Teilchenabstände.
//		Im zweiten Gradientenverfahren wird grad H mit einer Teilchenspezifischen Schrittweite multipliziert, die proportiional zum Abstand des nächsten Nachbarn ist un din den Algorithmus
//
//			r_(i+1) = r_i - grad_r H/|grad_r H| * min(dist_ij) * dt
//			p_(i+1) = p_i - grad_p H/|grad_r H| * min(dist_ij) * dt
//
//		eingesetzt. Auch hier wird der Gradient nur in den y- und z-Komponenten der Vektoren genommen.
//
//		Anwendung der Verfahren
//		-----------------------
//		Zuerst wird das 1. Verfahren mit großen Schrittweite angewnadt, bis der Durchmesser diam=max(dist) der Elektronenwolke sein Minimum erreicht hat. Hierbei wird die Schrittweite dts angewandt.
//		Danach wirs das 2. Verfahren mit Schrittweite dt0=0.5 für 100 Schritte angewandt.
//		Im letzten Teil wird wieder das 2. Verfahren mit Schrittweite dt0 angewandt, bis N_iter Schritte vorbei sind.
//
// Eingebundene Dateien
//			WW_tools.hxx
//
// Autor:       JT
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
	Array<double, 1>  num(15);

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
	int WW			= int(num(9));	// WW==0 > keine WW | WW==1 > WW aktiv
	int optimum		= int(num(10));	// optimum == 0 > Optimierung von r
									// optimum == 1 > Optimierung von p
									// optimum == 1 > Optimierung von r und p
	int N_iter		= int(num(11));
	int N_out		= int(num(12));
	double	dt0		= num(13);
	double	dts		= num(14);
	
	

	// Berechnung aller anderen Paramter
	//==================================
	double c	= 3.0e8;								       //Lichtgeschw.[m/s]

	double I	= 2.74e10*(a0/LL)*(a0/LL);			//[W/m^2], LL[m]
	double R	= pow( E*c/(M_PI*I), 1.0/3.0 );		//[W/m^2], E[J], c[m], R[m]
	double n_p	= 0.19*0.19*(a0*LL*LL)/(R*R);

	double tau	= R/c;
	double R0	= 0.19*2*M_PI*sqrt(a0);
	double R2	= R0*R0;
	double P	= E/tau;

	double Emono	= 5.15e-9*c*tau/LL*sqrt(P);
	double gamma0	= 1.0/(R0*R0)*(sqrt(1.0 + R0*R0*R0*R0/4.0 + 2.0*R0*R0*Emono*2000.0)-1.0);
		   gammab	*= gamma0/100.0;
	double V		= sqrt(1.0-1.0/(gamma0*gamma0));

	double Omega		= 0.0024*sqrt(n_p)/(LL*1.0e9);
	double Lambda_WW	= 0.5*Omega/137.0; // die 1/2 kommt aus den Formeln

	double R22	= R2-xi*xi;
	double rho	= sqrt(R2-xi*xi);
				
	Array<double, 1>	y0(6*N), k0(6*N);
	Array<double, 1>	dt(6*N);

	std::tr1::mt19937 eng;  // a core engine class 

	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
	out_file.open(LogFileName.c_str(), ios::out);
	

	// Startvertilungen
	//==================
	double	EW	= sqrt(gammab*gammab-1);		// Mittelwert der Impuslverteilung
			Var	*= EW/100.0;					// Varianz der Impulsverteilung
				
	std::tr1::normal_distribution<double>	normal_gen(EW, sqrt(Var));
	std::tr1::uniform_real<double>			uniform_gen1(0,p_perp/100.0);
    std::tr1::uniform_real<double>			uniform_gen2(0,2.0*M_PI);
	std::tr1::uniform_real<double>			uniform_gen3(-R0,R0);

	for (int i=0; i<=l; i+=6)
	{
		int isin = 0;
		while ( isin == 0 )
		{
			double x1 = uniform_gen1(eng);
			double x2 = uniform_gen2(eng);

			double p0 = normal_gen(eng);

			y0(i+0) = p0*sqrt(1.0-x1*x1);
			y0(i+1) = p0*x1*cos(x2);
			y0(i+2) = p0*x1*sin(x2);

			y0(i+3) = xi;
			y0(i+4) = uniform_gen3(eng);
			y0(i+5) = uniform_gen3(eng);

			if ( y0(i+4)*y0(i+4) + y0(i+5)*y0(i+5) <= R22 )	isin = 1;
		}
	}
	k0 = 0.0;

	int k_out	= N_out;
	int k		= 0;

	cout << k << endl;
	double H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

	out_file << k << " " << H << " ";
	for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	{
		out_file << y0(i) << " ";
	}
	out_file << endl;
	

	// Start mit Schrittweite dts, unnormiertes Verfahren
	//===================================================
	double diam1 = 2.0*R0;
	double diam2 = 3.0*R0;

	while ( diam1 < diam2 )
	{		
		k0 = 0.0;
		dt = 1.0;

		diam2 = diam1;
		if ( WW == 1 )	diam1 = grad_H_sep(k0,y0, l, num_proc, dt);
		else			diam1 = calc_dt(y0, l, num_proc, dt);
		k0 *= Lambda_WW;

		cout << "diam1 = " << diam1 << endl;

		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
		{
			double g = gamma(y0(Range(i+0,i+2)));
			
			k0(i+0) = 0.0;							// fällt weg wegen 2D
			k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
			k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
			k0(i+3) = 0.0;							// fällt weg wegen 2D
			k0(i+4) += y0(i+1)/g;
			k0(i+5) += y0(i+2)/g;
		}

		switch ( optimum )
		{
		case 0: 		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i+3,i+5))	-= k0(Range(i,i+2))*dts;
						}
						break;
		case 1:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i,i+2))	-= k0(Range(i+3,i+5))*dts;
						}
						break;
		case 2:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i,i+2))	-= k0(Range(i+3,i+5))*dts;
							y0(Range(i+3,i+5))	-= k0(Range(i,i+2))*dts;
						}
		}

		k++;

		cout << k << endl;
		H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

		out_file << k << " " << H << " ";
		for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
		{
			out_file << y0(i) << " ";
		}
		out_file << endl;
	}

	if ( WW == 1 )
	{
		// Erster NN-Block mit 100 Schritten der Schrittweite 0.5 und Ausgabezahl 10
		//==========================================================================
		int kk = 1;
		while ( kk*10 <= k )	kk++;
		k_out = kk*10;
		cout << "N_out = " << 1 << endl;

		for ( int kk = 1; kk <= 100; kk++)
		{
			k0 = 0.0;
			dt = 1.0;
				
			grad_H_sep(k0, y0, l, num_proc, dt);
			k0 *= Lambda_WW;
			dt *= 0.5;

			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
			{
				double g = gamma(y0(Range(i+0,i+2)));
			
				k0(i+0) = 0.0;							// fällt weg wegen 2D
				k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
				k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
				k0(i+3) = 0.0;							// fällt weg wegen 2D
				k0(i+4) += y0(i+1)/g;
				k0(i+5) += y0(i+2)/g;
			}

			switch ( optimum )
			{
			case 0: 		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
							{
								y0(Range(i+3,i+5))	-= k0(Range(i,i+2))/norm(k0(Range(i,i+2)))*dt(i);
							}
							break;
			case 1:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
							{
								y0(Range(i,i+2))	-= k0(Range(i+3,i+5))/norm(k0(Range(i+3,i+5)))*dt(i);
							}
							break;
			case 2:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
							{
								y0(Range(i,i+2))	-= k0(Range(i+3,i+5))/norm(k0(Range(i+3,i+5)))*dt(i);
								y0(Range(i+3,i+5))	-= k0(Range(i,i+2))/norm(k0(Range(i,i+2)))*dt(i);
							}
			}

			k++;			

			if ( k >= k_out )
			{
				cout << k << endl;
				H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

				out_file << k << " " << H << " ";
				for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
				{
					out_file << y0(i) << " ";
				}
				out_file << endl;
						
				k_out += 10;
			}	
		}
	}


	// Zweiter NN-Block mit restlichen Schritten der Schrittweite dt0 und Ausgabezahl N_out
	//=====================================================================================
	int kk = 1;
	while ( kk*N_out <= k )	kk++;
	k_out = kk*N_out;
	cout << "N_out = " << N_out << endl;

	while ( k < N_iter )
	{
		k0 = 0.0;
		dt = 1.0;
				
		if ( WW == 1 )	grad_H_sep(k0,y0, l, num_proc, dt);
		else			calc_dt(y0, l, num_proc, dt);
		k0 *= Lambda_WW;
		dt *= dt0;

		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
		{
			double g = gamma(y0(Range(i+0,i+2)));
			
			k0(i+0) = 0.0;							// fällt weg wegen 2D
			k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
			k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
			k0(i+3) = 0.0;							// fällt weg wegen 2D
			k0(i+4) += y0(i+1)/g;
			k0(i+5) += y0(i+2)/g;
		}

		switch ( optimum )
		{
		case 0: 		for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i+3,i+5))	-= k0(Range(i,i+2))/norm(k0(Range(i,i+2)))*dt(i);
						}
						break;
		case 1:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i,i+2))	-= k0(Range(i+3,i+5))/norm(k0(Range(i+3,i+5)))*dt(i);
						}
						break;
		case 2:			for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
						{
							y0(Range(i,i+2))	-= k0(Range(i+3,i+5))/norm(k0(Range(i+3,i+5)))*dt(i);
							y0(Range(i+3,i+5))	-= k0(Range(i,i+2))/norm(k0(Range(i,i+2)))*dt(i);
						}
		}

		k++;			

		if ( k >= k_out )
		{
			cout << k << endl;
			H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

			out_file << k << " " << H << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
			{
				out_file << y0(i) << " ";
			}
			out_file << endl;
						
			k_out += N_out;
		}			
	}
	out_file.close();
	
	
	return(0);
}

