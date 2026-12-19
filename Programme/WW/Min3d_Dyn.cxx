#define NAME "Min3d_Dyn.cxx"
#define DATUM "16.01.2014"
//#define BZ_THREADSAFE
//==================================================================
//		Zu weiteren Details siehe :::
//
// Beschreibung:
//		Erst wird ein stationärer Zustand erzeugt. Dann wird eine dynamische 3D-Simulation laufen gelassen.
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

	int N			= int(num(6));
	int l			= 6*N-1;
	
	int sim			= int(num(7));
	int WW			= int(num(8));	// WW==0 > keine WW | WW==1 > WW aktiv
	int optimum		= int(num(9));	// optimum == 0 > Optimierung von r
									// optimum == 1 > Optimierung von p
									// optimum == 1 > Optimierung von r und p
	
	int N_iter		= int(num(10));
	int N_out		= int(num(11));	

	double dt0		= num(12);
	double dts		= num(13);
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
	double P	= E/tau;

	double Emono	= 5.15e-9*c*tau/LL*sqrt(P);
	double gamma0	= 1.0/(R0*R0)*(sqrt(1.0 + R0*R0*R0*R0/4.0 + 2.0*R0*R0*Emono*2000.0)-1.0);
		   gammab	*= gamma0/100.0;
	double V		= sqrt(1.0-1.0/(gamma0*gamma0));

	double Omega		= 0.0024*sqrt(n_p)/(LL*1.0e9);
	double Lambda_WW	= 0.5*Omega/137.0; // die 1/2 kommt aus den Formeln
			
	Array<double, 1>	y0(6*N), y1(6*N), k0(6*N), dt(6*N);
	Array<int, 1>		NO(6*N);

	std::tr1::mt19937 eng;  // a core engine class 

	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
	
	cout << " argc = " << argc << endl;
	int k	 = 0;
	double H = 0.0;

	if ( argc == 3 )
	{
		// Startvertilungen aus alter Simulation einlesen
		//===============================================
		ifstream fin;
		fin.open(argv[2]);
		string line1, line2;
		if(fin.is_open()) 
		{		
			while (!fin.eof())
			{
				getline(fin,line1);								// Read the current line
				swap(line1, line2);
			}
		}
		fin.close();

		ofstream temp_out;
		temp_out.open("temp.dat");
		temp_out << line1;
		temp_out.close();

		ifstream temp_in;
		temp_in.open("temp.dat");

		temp_in >> k;
		temp_in >> H;

		for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
		{
			temp_in >> y0(i);
		}

		cout << " k = " << k << endl;

		out_file.open(LogFileName.c_str(), ios::out | ios::app);
	}
	else
	{
		out_file.open(LogFileName.c_str(), ios::out);


		// Startvertilungen
		//==================
		double	EW  = sqrt(gammab*gammab-1);		// Mittelwert der Impuslverteilung
				Var *= EW/100.0;							// Varianz der Impulsverteilung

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

				y0(i+3) = uniform_gen3(eng);
				y0(i+4) = uniform_gen3(eng);
				y0(i+5) = uniform_gen3(eng);

				if ( y0(i+3)*y0(i+3) + y0(i+4)*y0(i+4) + y0(i+5)*y0(i+5) <= R2 )	isin = 1;
			}
		}
		k0 = 0.0;

		int k_out	= N_out;
		k		= 0;

		cout << k << endl;
		H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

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
			
				k0(i+0) += ( 1.0 + V )*y0(i+3)/4.0;
				k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
				k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
				k0(i+3) += y0(i+0)/g - V;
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
			//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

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
			cout << "N_out = " << 10 << endl;

			for ( kk = 1; kk <= 100; kk++)
			{
				k0 = 0.0;
				dt = 1.0;
				
				if ( WW == 1 )	grad_H_sep(k0, y0, l, num_proc, dt);
				k0 *= Lambda_WW;
				dt *= 0.5;

				for (int i=y0.lbound(0); i<=y0.ubound(0)-5; i+=6)
				{
					double g = gamma(y0(Range(i+0,i+2)));
			
					k0(i+0) += ( 1.0 + V )*y0(i+3)/4.0;
					k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
					k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
					k0(i+3) += y0(i+0)/g - V;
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
	}
	

	// Zweiter NN-Block mit restlichen Schritten der Schrittweite dt0 und Ausgabezahl N_out
	//=====================================================================================
	int kk = 1;
	while ( kk*N_out <= k )	kk++;
	int k_out = kk*N_out;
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
			
			k0(i+0) += ( 1.0 + V )*y0(i+3)/4.0;
			k0(i+1) += ( 1.0 + V )*y0(i+4)/4.0;
			k0(i+2) += ( 1.0 + V )*y0(i+5)/4.0;
			k0(i+3) += y0(i+0)/g - V;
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
			//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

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


	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt - dynamischer Teil
	//==========================================================================
	LogFileName = Int2String(sim) + "_dyn.dat";
	out_file.open(LogFileName.c_str(), ios::out);
	
	double t = 0.0;
	H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

	out_file << t << " " << H << " ";
	for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	{
		out_file << y0(i) << " ";
	}
	out_file << endl;

	double t_out	= dyn_out;

	R = R0;
	int q = -1;	
	while ( t < dyn_end )
	{				
		rk4step(y0, y1, NO, t, dt_dyn, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
		swap(y0, y1);
		t += dt_dyn;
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
						
			t_out += dyn_out;
		}
	}
	out_file.close();
	
	
	return(0);
}

