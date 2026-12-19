#define NAME "Crys_Scan.cxx"
#define DATUM "10.02.2014"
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
//		Im ersten Teil werden die Bewegungsgleichungen NICHT gelöst.
//		Im zweiten Teil werden die BEwegunggleichungen gelöst.

//		Die Bewegungsgleichungen werden NICHT gelöst, denn das hier ist eine NICHT kinetische Simulation.
//		Es wird das Gradientenverfahren mit fester Schrittweite und in dem Algorithmus
//
//			r_(i+1) = r_i - grad_r H * dt
//			p_(i+1) = p_i - grad_p H * dt
//
//		eingesetzt. Die Schrittweite dt wird immer neu bestimmt.
//
//		Der Durchmesser der Elektronenwolke diam=max(dist) soll minimiert werden.
//		Wächst der Durchmesser in einem Schritt zu sehr, ist ein Elektron aus der Verteilung geflogen und der letzte Schritt wird verworfen. Die neue Schrittweite ist dann dt0=dt*0.5.
//		Das Equilibrium kann sich für dim=3 nicht ausformen. Deshalb heißt die Verwerfngsbedingung für dim=3: diam1 > 1.1*diam2.
//
// Eingebundene Dateien
//			WW_tools.hxx
//
// Autor:       JT
// 
// TODO: ACHTUNG: H wird nicht berechnet!!!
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

#include <random/uniform.h>
#include <random/normal.h>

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
	Array<double, 1>  num(18);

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

	double gammab	= num(3);	//[MeV]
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
	int dim			= int(num(12));
	double	dts		= num(13);
	double red		= num(14);

	double dt_dyn	= num(15);
	double dyn_end	= num(16);
	double dyn_out	= num(17);
	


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
		   gammab	*= 2.0; // [MeV] --> oE
	double V		= sqrt(1.0-1.0/(gamma0*gamma0));

	double Omega		= 0.0024*sqrt(n_p)/(LL*1.0e9);
	double Lambda_WW	= 0.5*Omega/137.0; // die 1/2 kommt aus den Formeln
			
	Array<double, 1>	y0(6*N), y1(6*N), y2(6*N), k0(6*N), dummi(6*N);
	Array<int, 1>		NO(6*N);
	dummi = 0.0;

	int k	 = 0;
	double H = 0.0;
	double t = 0.0;
	
	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
	
	if  (argc == 4)
	{
		// Dynamische Verteilung aus alter Simulation einlesen
		//====================================================
		ifstream fin;
		fin.open(argv[3]);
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
		
		temp_in >> t;
		temp_in >> H;

		for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
		{
			temp_in >> y0(i);
		}
		temp_in.close();
		y2 = y1;
		y1 = y0;
	}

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
		temp_in.close();
		y2 = y1;
		y1 = y0;

		cout << " k = " << k << endl;

		out_file.open(LogFileName.c_str(), ios::out | ios::app);
	}
	
	if( argc == 2 ) 
	{
		out_file.open(LogFileName.c_str(), ios::out);


		// neue Startvertilung
		//====================
		double	EW  = sqrt(gammab*gammab-1);		// Mittelwert der Impuslverteilung
				Var *= EW/100.0;					// Varianz der Impulsverteilung
				
		ranlib::UniformClosed<double>	uniform_gen;
		ranlib::Normal<double>   		normal_gen(EW, sqrt(Var));

		for (int i=0; i<=l; i+=6)
		{
			int isin = 0;
			while ( isin == 0 )
			{
				double x1 = uniform_gen.random()*p_perp/100.0;
				double x2 = uniform_gen.random()*2.0*M_PI;

				double p0 = normal_gen.random();

				y0(i+0) = p0*sqrt(1.0-x1*x1);
				y0(i+1) = p0*x1*cos(x2);
				y0(i+2) = p0*x1*sin(x2);

				if ( dim == 3 )	y0(i+3) = -R0 + uniform_gen.random()*2.0*R0;
				if ( dim == 2 ) y0(i+3) = xi;
				y0(i+4) = -R0 + uniform_gen.random()*2.0*R0;
				y0(i+5) = -R0 + uniform_gen.random()*2.0*R0;

				if ( y0(i+3)*y0(i+3) + y0(i+4)*y0(i+4) + y0(i+5)*y0(i+5) <= R2 )	isin = 1;
			}
		}	
		k0 = 0.0;

		cout << k << endl;
		//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

		out_file << k << " " << H << " ";
		for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
		{
			out_file << y0(i) << " ";
		}
		out_file << endl;
	}


	// Start mit Schrittweite dts, danach Verkleinerung um den Faktor red
	//===================================================================
	cout << "Start mit Schrittweite dts, danach Verkleinerung um den Faktor red" << endl;
	double diam1 = 2.0*R0;
	double diam2 = 0.0;
	double dt	 = dts;

	if ( dim == 3 && argc <= 3 )
	{
		while ( k < N_iter )
		{		
			k0 = 0.0;
			diam2 = diam1;
			diam1 = 0.0;

			if ( WW == 1 )	diam1 = grad_H_sep(k0,y0, l, num_proc, dummi);
			else			diam1 = calc_dt(y0, l, num_proc, dummi);
			k0 *= Lambda_WW;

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

			if ( diam1 > 1.1*diam2 )
			{
				y0 = y2;
				dt *= red;
				k--;
				cout << "dt = " << dt << endl;
			}
			else
			{
				y2 = y1;
				y1 = y0;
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
				k++;
			}

			//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

			out_file << k << " " << H << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
			{
				out_file << y0(i) << " ";
			}
			out_file << endl;

			cout << k << " | diam1 = " << diam1 << endl;		
		}
	}

	if ( dim == 2 && argc <= 3 )
	{
		while ( k < N_iter )
		{		
			k0 = 0.0;
			diam2 = diam1;
			diam1 = 0.0;

			if ( WW == 1 )	diam1 = grad_H_sep(k0,y0, l, num_proc, dummi);
			else			diam1 = calc_dt(y0, l, num_proc, dummi);
			k0 *= Lambda_WW;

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

			if ( diam1 > diam2 )
			{
				y0 = y2;
				dt *= red;
				k--;
				cout << "dt = " << dt << endl;
			}
			else
			{
				y2 = y1;
				y1 = y0;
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
				k++;
			}
			
			//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

			out_file << k << " " << H << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
			{
				out_file << y0(i) << " ";
			}
			out_file << endl;

			cout << k << " | diam1 = " << diam1 << endl;		
		}
	}
	out_file.close();
	

	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt - dynamischer Teil
	//==========================================================================
	cout << "Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt - dynamischer Teil" << endl;
	//cout << "Entfaellt bis auf Weitres..." << endl;

	if ( argc == 4 )
	{
		LogFileName = Int2String(sim) + "_dyn.dat";
		out_file.open(LogFileName.c_str(), ios::out | ios::app);

		cout << " t = " << t << endl;
		cout << " dyn_end = " << dyn_end << endl;

		double t_out = t + dyn_out;

		int q = -1;	

		if ( dt_dyn > 0.0 )
		{
			while ( t < dyn_end )
			{				
				rk4step(y0, y1, NO, t, dt_dyn, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
				swap(y0, y1);
				t += dt_dyn;
				R   = R0;
							
				if ( t >= t_out )
				{
					cout << t << endl;
					//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R);

					out_file << t << " " << H << " ";
					for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
					{
						out_file << y0(i) << " ";
					}
					out_file << endl;
						
					t_out += dyn_out;
				}
			}
		}
		else
		{
			while ( t > dyn_end )
			{				
				rk4step(y0, y1, NO, t, dt_dyn, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
				swap(y0, y1);
				t += dt_dyn;
				R   = R0;
							
				if ( t <= t_out )
				{
					cout << t << endl;
					//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R);

					out_file << t << " " << H << " ";
					for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
					{
						out_file << y0(i) << " ";
					}
					out_file << endl;
						
					t_out += dyn_out;
				}
			}
		}
	}
	else
	{
		LogFileName = Int2String(sim) + "_dyn.dat";
		out_file.open(LogFileName.c_str(), ios::out);
	
		double t = 0.0;
		//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

		out_file << t << " " << H << " ";
		for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
		{
			out_file << y0(i) << " ";
		}
		out_file << endl;

		double t_out = dyn_out;

		int q = -1;	

		if ( dt_dyn > 0.0 )
		{
			while ( t < dyn_end )
			{				
				rk4step(y0, y1, NO, t, dt_dyn, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
				swap(y0, y1);
				t += dt_dyn;
				R   = R0;
							
				if ( t >= t_out )
				{
					cout << t << endl;
					//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R);

					out_file << t << " " << H << " ";
					for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
					{
						out_file << y0(i) << " ";
					}
					out_file << endl;
						
					t_out += dyn_out;
				}
			}
		}
		else
		{
			while ( t > dyn_end )
			{				
				rk4step(y0, y1, NO, t, dt_dyn, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
				swap(y0, y1);
				t += dt_dyn;
				R   = R0;
							
				if ( t <= t_out )
				{
					cout << t << endl;
					//H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R);

					out_file << t << " " << H << " ";
					for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
					{
						out_file << y0(i) << " ";
					}
					out_file << endl;
						
					t_out += dyn_out;
				}
			}
		}
	}
	out_file.close();
	
	return(0);
}

