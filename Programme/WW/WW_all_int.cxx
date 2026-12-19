#define NAME "WW_all_int.cxx"
#define DATUM "04.09.2013"
//#define BZ_THREADSAFE
//==================================================================
//		Zu weiteren Details siehe :::
//
// Beschreibung:
//		Wichtig
//		-------
//		Anders als in den anderen Projekten werden hier 3 Plasmaparameter vorgegeben, d.h. E, LL, und a0 werden aus Matlab übernommen. Gerechnet wird mit einem sphärischen Laserpuls, d.h. wir nehmen tau=R/c, an.
//		Alle anderen Parameter werden hier mit Hilfe von Gordienkos Skalierungsgesetzen berechnet. Dabei werden alle einheiten in kg, m, s angegebe.
//		Es sind zwei grundlegende Injektionsmethoden verfügbar:
//		1) Seizeninjektion eines schmalen Elektronenstrahls.
//		2) Einmalige Injektion einer auf der hinteren Bubbleschale verteilten Elektronen.
//		Die Schrittweite wird auf dt=0.1 fest gelegt.
//		Es werden alle Coulomb-WW aus Landau-Lifschitz klassischer Feldtheorie $65 berücksichtigt.
//		3) Wenn der Elektronenbunch vorgegeben ist, wird die Energieverteilung der Elektronen im Bunch realistisch gestalltet, d.h. die Elektronen in der Bubble-Mitte haben gamma = Emono und die am linken Ende haben gamma=gamma0.
//
//		Zum Strahl
//		----------
//		Die mittlere kinetische Elektronenenergie des Elektronenstrahls ist gleich dem gamma-faktor der Bubble. Die Impulse sind Gauß-verteilt.
//		Es wird ein Teilchenstrahl simuliert, der sich unter dem Winkel alpha der Bubble nähert.
//		Der Auftreffpunkt des Elektronenstrahls auf die Bubble ist (-R0*sin(beta), R0*cos(beta) 0 ), beta >= 0.
//		Der Elektronenstrahl ist ein Quader mit Kantenlänge axbxb, b=a/2, a=x*R0.
//		Wegen der Rotationssymmetrie der Bubble liegt alpha immer in der x-y-Ebene.
//		Der Integartor wird so gebaut, dass er die Startverteilung selbst generiert.
//		Die Anzahl der Teilchen N ist immer die Gesamtzahl an Elektronen in der Simulation.
//		Der Elektronenstrahl wird mit der langen Seite parallel zur xi-Achse orientiert!
//
//		Allgemeines
//		-----------
//		t_end wird statisch im Starter definiert, um die verschiedenen Simulationen vergelichen zu können.
//		Es wird ein homogenes Hintergrundplasma angenommen, aber nicht berechnet.
//		Die Integration erfolgt in einem bewegten System, in dem die Bubblemitte ruht.
//		Der gamma_Faktor der Bubblefront ist stets derjenige der Lasers gamma0.
//		Die Bubble wird als spährisch symmertisch angenommen.
//		Die Bubblerückseite bewegt sich mit einer beliebigen Geschwindigkeit, die im Starter festgelegt ist.
//
//		Ein-/ Ausgabe
//		-------------
//		Es wird ein ini.file aus Matlab oder einer Shell eingelesen.
//		Es wird für jedes Teilchen eine eigene Trajektorie-Dateien angelegt.
//		Die Dateien werden alle in einem Ordner gespeichert.
//
//		Es werden die zeitabhängigen Bewegungsgleichungen im physikalisch Modell
//
//			dp_x/dt = - 1/4*[(1+V)*xi + 1/2*d(R^2)/dt] + py/gamma*y/4 + pz/gamma*z/4
//			dp_y/dt = - [1+px/gamma]*y/4						
//			dp_z/dt = - [1+px/gamma]*z/4						
//			dxi/dt	=	px/gamma - V		
//			dy/dt	=	py/gamma			
//			dz/dt	=	pz/gamma			
//
//			V		=	V0 + dV/2;
//			R(t)	=	R0 - dV/2*t
//
//			dV		=	Vr - V0;
//			V0		=	sqrt(1-1/gamma0^2)
//			Vr		=	sqrt(1-1/gammar^2)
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
//#include <time.h>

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

	double alpha	= num(3);	// in grad
	alpha  *= -2*M_PI/360;		// der Winkel geht nach recht!
		
	double a		= num(4);
	double b		= a/2.0;
	double shift	= num(5);
	double gammab	= num(6);
	double Var		= num(7);

	int N			= int(num(8));
	int l			= 6*N-1;
	
	double t_end	= num(9);
	double dt_out	= num(10);
	int	sim			= int(num(11));
	int WW			= int(num(12)); // WW==0 > keine WW | WW==1 > WW aktiv
	double dt		= num(13);
	
	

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

	a *= R0/100.0;
	b *= R0/100.0;         // kleine Halbachse
		
	Array<double, 1>	y0(6*N), y1(6*N), k0(6*N);
	Array<double, 1>	vec_V(2), V_e(2), M(2);
	Array<int, 1>		NO(6*N);
		
	std::tr1::mt19937 eng;  // a core engine class

	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
	out_file.open(LogFileName.c_str(), ios::out);
	

	// Startvertilungen
	//==================
    std::tr1::uniform_real<double> uniform_gen0(0.0, M_PI);
	std::tr1::uniform_real<double> uniform_gen1(-R0, 0.0);
	std::tr1::uniform_real<double> uniform_gen2(0.0, 0.5*R0);
	std::tr1::uniform_real<double> uniform_gen3(0.0, 2*M_PI);

	if ( alpha == 0.0 )
	{
		double p_max = sqrt(Emono*Emono*4.0e+6 - 1.0);
		double p_min = sqrt(gamma0*gamma0 - 1.0);

		for (int i=0; i<=l; i+=6)
		{			
			double x1 = uniform_gen1(eng);
			double x2 = uniform_gen2(eng);
			double x3 = uniform_gen3(eng);

			y0(i+3) =  x1;
			y0(i+4) =  x2*sin(x3);
			y0(i+5) =  x2*cos(x3);

			y0(i+0) = p_min + (p_min-p_max)*x1*x1/R2 + p_max;
			y0(i+1) = 0.0;
			y0(i+2) = 0.0;
		}
		y1 = 0.0;
		NO = 0;
	}
	else
	{	
		gammab	*= gamma0/100.0;
		double	EW  = sqrt(gammab*gammab-1.0);		// Mittelwert der Impuslverteilung
				Var *= EW/100.0;				// Varianz der Impulsverteilung

		std::tr1::normal_distribution<double> normal_gen(EW, sqrt(Var));

		vec_V(0) = cos(alpha)*EW/gammab - V;
		vec_V(1) = sin(alpha)*EW/gammab;
		V_e		 = vec_V/norm(vec_V);

		M = -V_e*b;
		M(0) += shift;
		M(1) += sqrt(R0*R0-shift*shift);
		
		for (int i=0; i<=l; i+=6)
		{
			double p0 = normal_gen(eng);

			y0(i+0) = p0*cos(alpha);
			y0(i+1) = p0*sin(alpha);
			y0(i+2) = 0.0;

			double x1 = uniform_gen0(eng);
			double x2 = uniform_gen0(eng);
			double x3 = uniform_gen0(eng);

			y0(i+3) =  M(0) - a/2.0 + x1*a/M_PI;
			y0(i+4) =  M(1) - b/2.0 + x2*b/M_PI;
			y0(i+5) =		- b/2.0 + x3*b/M_PI;
		}
		y1 = 0.0;
		NO = 0;
	}

	double t = 0.0;
	out_file << t << " ";
	for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	{
		out_file << y0(i) << " ";
	}
	out_file << endl;
		

	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt
	//=======================================================
	double q	 = -1.0;
	double t_out = dt_out;
	

	while ( t < t_end )
	{
		//cout << t << endl;
		rk4step(y0, y1, NO, t, dt, R0, V, q, R2, Lambda_WW, l, WW, num_proc);
					
		swap(y0, y1);
		t += dt;
							
		if ( t >= t_out )
		{
			cout << t << endl;

			out_file << t << " ";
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

