#define NAME "H_min_sep.cxx"
#define DATUM "17.12.2013"
//#define BZ_THREADSAFE
//==================================================================
//		Zu weiteren Details siehe :::
//
// Beschreibung:

//		Ein-/ Ausgabe
//		-------------
//		Es wird ein ini.file aus Matlab oder einer Shell eingelesen.
//		Es wird für jedes Teilchen eine eigene Trajektorie-Dateien angelegt.
//		Die Dateien werden alle in einem Ordner gespeichert.
//
//
//			durch einen rungeKutta 4.Ordnung im Gradientenmodel gelöst. Etwaige Strahlungsterme werden der rechten Seite hinzu gefügt.
//
// Anmerkung: Jedes Elektron wird mit einer eigenen Schrittweite verschoben.
//
// Eingebundene Dateien
//			WW_tools.hxx
//
// Autor:       JT
// 
// Zuletzt geändert am: Um die Konvergenz zu beschleunigen, wird das Elektronenensemble anfangs mit Schrittweite dt0 = R0/10 komprimiert. Danach erfolgt die bekannte Schrittweitensteuerung.
//						Das Programm ist in wei Teile aufgespalten: Zuerst wird mit fester großer Schrittweite dt0 und nächster Nachbar-Abschätzung eine schnelle Konvergenz erreicht. Sobald sich er Durchmesser der Elektronenwolke nicht weiter verringert, 
//						wird das gleiche Verfahren mit Schrittweite dt weiter geführt.
//						Die Startverteilung ist Mist. Jetzt werden die Elektronen in [-R0 R0]^3  erzeugt und als Startort genommen, falls der Ort in der Bubble liegt.
//						Die Nächster-Nachbar Abschätzung in der Startphase ist Mist. Wir setzen hier wieder Schrittweite ~ grad H_ww * dt0 an. --> Die Normierung fällt weg!
//						Der letzte Schritt in der Startphase wird ignoriert.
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
	Array<double, 1>  num(14);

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
	int N_iter		= int(num(8));
	int N_out		= int(num(9));
	int WW			= int(num(10));	// WW==0 > keine WW | WW==1 > WW aktiv
	int optimum		= int(num(11));	// optimum == 0 > Optimierung von r
									// optimum == 1 > Optimierung von p
									// optimum == 1 > Optimierung von r und p
	double	dt0		= num(12);
	double	dts		= num(13);
	
	

	// Berechnung aller anderen Paramter
	//==================================
	double c	= 3.0e8;								       //Lichtgeschw.[m/s]

	double I	= 1.37e6*(a0/LL)*(a0/LL);						//[W/cm^2], LL[m]
	double R	= pow( E*c*100.0/(M_PI*I), 1.0/3.0 )/100.0;		//[W/cm^2], E[J], c[m], R[m]
	double Dn	= 4.0*M_PI*M_PI*R*R/(a0*LL*LL);

	double tau	= R/c;
	double R0	= sqrt(a0);
	double R2	= R0*R0;
	double P	= E/tau;

	double Emono	= 3.6e-9*c*tau/LL*sqrt(P);
	double gamma0	= 1.0/(R0*R0)*(sqrt(1.0 + R0*R0*R0*R0/4.0 + 2.0*R0*R0*Emono*2000.0)-1.0);
			gammab	*= gamma0/100.0;
	double V		= sqrt(1.0-1.0/(gamma0*gamma0));

	double n_p			= 1.0/Dn;
	double Omega		= 0.0024*sqrt(n_p)/(LL*1.0e9);
	double Lambda_WW	= 0.5*Omega/137.0; // die 1/2 kommt aus den Formeln
			
	double H;
	int k_out	= N_out;
	int k		= 0;

	Array<double, 1>	y0(6*N), k0(6*N);
	Array<double, 1>	dt(6*N);
	Array<int, 1>		NO(6*N);

	std::tr1::mt19937 eng;  // a core engine class 

	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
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

	cout << k << endl;
	H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

	out_file << k << " " << H << " ";
	for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	{
		out_file << y0(i) << " ";
	}
	out_file << endl;
		

	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt
	//=======================================================
	dt = 1.0;

	double diam1 = 2.0*R0;
	double diam2 = 3.0*R0;

	while ( diam1 < diam2 )
	{		
		k0 = 0.0;
		NO = 0;

		diam2 = diam1;
		if ( WW == 1 )	diam1 = grad_H_sep(k0, NO, y0, l, num_proc, dt);
		k0 *= Lambda_WW;

		cout << "diam1 = " << diam1 << endl;
		if ( diam1 < diam2 )
		{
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
			H = calc_H(y0, WW, num_proc, l, V, Lambda_WW, R0);

			out_file << k << " " << H << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
			{
				out_file << y0(i) << " ";
			}
			out_file << endl;
		}
	}

	int kk = 0;
	while ( kk*N_out <= k )	kk++;
	k_out = kk*N_out;
	cout << "N_out = " << N_out << endl;
	
	while ( k < N_iter )
	{
		k0 = 0.0;
		NO = 0;
				
		if ( WW == 1 )	grad_H_sep(k0, NO, y0, l, num_proc, dt);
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

