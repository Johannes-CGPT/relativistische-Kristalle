#define NAME "QMHD2D.cxx"
#define DATUM "26.07.2016"
//#define BZ_THREADSAFE
//==================================================================
// Beschreibung:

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

#include "TC_tools.hxx"

using namespace blitz;


int main( const int argc, const char* argv[] )
{
	int num_proc = 8;
	Range all = Range::all();
	


	// Argumente aus ini.file übernehmen
	//==================================
	int in = 1;
	ifstream indata;
	Array<double, 1>  num(19);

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
	double gammab	= num(0);	//[MeV]
	double Var_b	= num(1);
	double p_perp	= num(2);

	double gammap	= num(3);	//[MeV]
	double Var_p	= num(4);

	double ax		= num(5);
	double ay		= num(6);
	double az		= num(7);

	double sigma_x	= num(8);
	double sigma_y	= num(9);
	double sigma_z	= num(10);

	int Ne			= int(num(11));
	int Np			= int(num(12));
	int Nb			= int(num(13));
	int N = Ne + Np + Nb;

	int le			= 8*Ne-1;
	int lp			= le + 8*Np;
	int lb			= lp + 8*Nb;
	int l			= 8*N-1;
	
	int sim			= int(num(14));
	int e_max		= int(num(15));

	double dt		= num(16);
	double t_end	= num(17);
	double dt_out	= num(18);
	double t_out	= 0.0;
	


	// Berechnung aller anderen Paramter
	//==================================	
	Array<double, 1>	y0(8*N), y1(8*N);
	Array<int, 2>		E(e_max,N);
	double t = 0.0;
	
	string LogFileName = Int2String(sim) + ".dat";
	ofstream out_file;
	
	cout << " t_end = " << t_end << endl;

	if  (argc == 3)
	{
		// Dynamische Verteilung aus alter Simulation einlesen
		//====================================================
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
		
		temp_in >> t;

		for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
		{
			temp_in >> y0(i);
		}
		temp_in.close();
		y1 = y0;
	}
	
	if( argc == 2 ) 
	{
		out_file.open(LogFileName.c_str(), ios::out);

		// neue Startvertilung
		//====================
		double	EW_b  = sqrt(gammab*gammab-1);		// Mittelwert Impuslverteilung e-bunch
				Var_b *= EW_b/100.0;				// Varianz    Impulsverteilung e-bunch
		
		double	EW_p  = sqrt(gammap*gammap-1);		// Mittelwert Impuslverteilung Plasma
				Var_p *= EW_p/100.0;				// Varianz    Impulsverteilung Plasma

		ranlib::UniformClosed<double>	space_gen;
		ranlib::Normal<double>   		bunch_gen(EW_b, sqrt(Var_b));
		ranlib::Normal<double>   		plasma_gen (EW_p, sqrt(Var_p));

		for (int i=0; i<=le; i+=8)
		{			
			y0(i+0) = plasma_gen.random();
			y0(i+1) = plasma_gen.random();
			y0(i+2) = plasma_gen.random();

			y0(i+3) = ax	  + space_gen.random()*ax;
			y0(i+4) = -ay/2.0 + space_gen.random()*ay;
			y0(i+5) = -az/2.0 + space_gen.random()*az;

			y0(i+6) = -1;
			y0(i+7) = 1;
		}

		for (int i=le+1; i<=lp; i+=8)
		{
			y0(i+0) = plasma_gen.random();
			y0(i+1) = plasma_gen.random();
			y0(i+2) = plasma_gen.random();

			y0(i+3) = ax	  + space_gen.random()*ax;
			y0(i+4) = -ay/2.0 + space_gen.random()*ay;
			y0(i+5) = -az/2.0 + space_gen.random()*az;

			y0(i+6) = 1;
			y0(i+7) = 1835;
		}

		for (int i=lp+1; i<=lb; i+=8)
		{
			double x1 = space_gen.random()*p_perp/100.0;
			double x2 = space_gen.random()*2.0*M_PI;
			double p0 = bunch_gen.random();

			y0(i+0) = p0*sqrt(1.0-x1*x1);
			y0(i+1) = p0*x1*cos(x2);
			y0(i+2) = p0*x1*sin(x2);

			y0(i+3) = ax-2.0*sigma_x + space_gen.random()*2.0*sigma_x;
			y0(i+4) =		-sigma_y + space_gen.random()*2.0*sigma_y;
			y0(i+5) =		-sigma_z + space_gen.random()*2.0*sigma_z;

			y0(i+6) = -1;
			y0(i+7) = 1;
		}

		cout << t << endl;
		out_file << t << " ";
		for (int i=y0.lbound(0); i<=y0.ubound(0); i++) out_file << y0(i) << " ";
		out_file << endl;
		out_file.close();
	}	
	

	// Abarbeitung der Teilchen gleichzeitig, d.h. für ein dt - dynamischer Teil
	//==========================================================================
	out_file.open(LogFileName.c_str(), ios::out | ios::app);
	t_out = t + dt_out;

	while ( t <= t_end )
	{				
		rk4step(y0, y1, t, dt, l, ax, e_max, num_proc);
					
		swap(y0, y1);
		t += dt;
							
		if ( t >= t_out )
		{
			cout << t << endl;
			out_file << t << " ";
			for (int i=y0.lbound(0); i<=y0.ubound(0); i++) out_file << y0(i) << " ";
			out_file << endl;						
			t_out += dt_out;
		}
	}
	out_file.close();
	
	return(0);
}

