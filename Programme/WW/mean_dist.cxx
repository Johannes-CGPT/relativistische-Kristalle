#define NAME "mean_dist.cxx"
#define DATUM "12.02.2014"
//#define BZ_THREADSAFE
//==================================================================
// Beschreibung:

//		Ein-/ Ausgabe
//		-------------
//		Es wird ein ini.file aus Matlab oder einer Shell eingelesen.
//		Es wird der durchschnittliche Abstand von Elektronen berechnet.
//
// Eingebundene Dateien
//			WW_tools.hxx
//
// Autor:       JT
// 
// ACHTUNG: H wird nicht berechnet!!!
// TODO: 
//
// Änderung: 20.02.14	mean_dist kann kann jetzt auch den transversalen Durchmesser der Elektronenverteilung
//						in der y-z-Ebene berechnen. JT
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
	int num_proc = 1;
	Range all = Range::all();

	cout << argv[1] << endl;
	cout << argv[2] << endl;
	cout << argv[3] << endl;


	// allgemeine Start-Parameter
	//===========================
    istringstream iss1( argv[1] );
    int N;
    if (iss1 >> N)	 cout << "Conversion to N successful" << endl;

	istringstream iss2( argv[2] );
    int todo;
    if (iss2 >> todo) cout << "I know what to do." << endl;	// todo==0 -> mean_dist, todo==1 -> diameter, todo==2 -> filaments

	int l			= 6*N-1;
	Array<double, 1> y0(6*N), y1(6*N);

	
	// Startvertilungen aus alter Simulation einlesen
	//===============================================
	ifstream fin;
	fin.open(argv[3]);
	string line1, line2;
	if(fin.is_open()) 
	{		
		while (!fin.eof())
		{
			getline(fin,line1);			// Read the current line
			swap(line1, line2);
		}
	}
	else
	{
		cerr << "Error: input-file could not be read." << endl;
		exit(1);
	}
	fin.close();

	ofstream temp_out;
	temp_out.open("temp.dat");
	temp_out << line1;
	temp_out.close();

	ifstream temp_in;
	temp_in.open("temp.dat");

	int k;
	double H;

	temp_in >> k;
	temp_in >> H;
	temp_in >> y0(y0.lbound(0));
	if ( y0(y0.lbound(0))==0  )	
	{
		k += H;
		H = y0(y0.lbound(0));
		temp_in >> y0(y0.lbound(0));
	}

	for (int i=y0.lbound(0)+1; i<=y0.ubound(0); i++)
	{
		temp_in >> y0(i);
	}
	temp_in.close();

	//cout << "k,H,y01,y02,... = " << k << " " << H << " " << y0(0) << " " << y0(1) << " " << y0(2) << endl;


	// Endvertilungen aus alter Simulation einlesen
	//=============================================
	if ( todo == 1 )
	{
		fin.open(argv[5]);
		string line1, line2;
		if(fin.is_open()) 
		{		
			while (!fin.eof())
			{
				getline(fin,line1);			// Read the current line
				swap(line1, line2);
			}
		}
		else
		{
			cerr << "Error: input-file could not be read." << endl;
			exit(1);
		}
		fin.close();

		temp_out.open("temp.dat");
		temp_out << line1;
		temp_out.close();
		temp_in.open("temp.dat");
		
		temp_in >> k;
		temp_in >> H;

		for (int i=y1.lbound(0); i<=y1.ubound(0); i++)
		{
			temp_in >> y1(i);
		}
		temp_in.close();
	}


	if ( todo == 0 )
	{		
		double mean;
		mean = mean_dist( y0, l, N, num_proc );
		temp_out.open(argv[4]);
		temp_out << mean;
		temp_out.close();
	}
	if ( todo == 1 )
	{
		int num;
		double mean;
		mean = mean_dist( y0, l, N, num_proc );
		num = num_shift( y0, y1, mean );
		temp_out.open(argv[4]);
		temp_out << num;
		temp_out.close();
	}
	if ( todo == 2 )
	{
		Array<double, 2> STRUC(6*N,7);
		int n_fil;
		n_fil = filament(y0, l, N, num_proc, STRUC);
		temp_out.open(argv[4]);
		temp_out << STRUC(0,0) << " " << STRUC(0,1)  << " " << STRUC(0,2)  << " " << endl;
		for ( int i_fil = 1; i_fil <= n_fil; i_fil++)
		{
			for ( int j = 0; j<=6; j++)	temp_out << STRUC(i_fil,j) << " ";
			temp_out << endl;
		}
		temp_out.close();
	}

	
	return(0);
}

