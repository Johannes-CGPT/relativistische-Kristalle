#include <iostream>
#include <fstream>
#include <string>
#include <blitz/array.h>
#include <math.h>
#include "particle.hxx"

using namespace std;
using namespace blitz;

// KONSTRUKTOREN PARTICLE
// particle()										Standardkonstruktor
// particle(r,p,E,B,m,q, tstart, tout, tend)		Bildet aus Vektoren oder Doubles ein Teilchen
// particle(particle &P);							Copy-Konstruktor

particle::particle(){
	this->r = r; this-> p = p; 
	this->Eww = Eww; this->Bww = Bww; 
	this->m = m; this-> q = q; 
	r = 0; p = 0; Eww = 0; Bww = 0;
	m = 1; q = -1;
}

particle::particle(double rx, double ry, double rz, double px, double py, double pz, 
	double Ewwx, double Ewwy, double Ewwz, double Bwwx, double Bwwy, double Bwwz, 
	const double m, const double q){

	this-> r(0) = rx; this-> r(1) = ry; this-> r(2) = rz;
	this-> p(0) = px; this-> p(1) = py; this-> p(2) = pz;
	this-> Eww(0) = Ewwx; this-> Eww(1) = Ewwy; this-> Eww(2) = Ewwz;
	this-> Bww(0) = Bwwx; this-> Bww(1) = Bwwy; this-> Bww(2) = Bwwz;
	this-> m = m; this-> q = q;
}

particle::particle(vektor r, vektor p, vektor Eww, vektor Bww, const double m, const double q){
	this-> r = r; this-> p = p; 
	this-> Eww = Eww; this-> Bww = Bww;
	this-> m = m; this-> q = q;
}

particle::particle(const particle &P){
	this-> r = P.r; this-> p = P.r;
	this-> Eww = P.Eww; this-> Bww = P.Bww;
	this-> m = P.m; this-> q = P.q;
}

// MEMBERFUNKTIONEN PARTICLE
// init()						Besetzt r mit gleichv. Zufallszahlen im Ellipsoid und p mit normalv. Zufallszahlen
// print()						Ausgabe von r, p
// printFields()				Ausgabe von E, B
// setPosition(r)				Manipulieren des Ortes via Vektor oder 3x Double
// setMomentum(p)				Manipulieren des Impulses via Vektor oder 3x Double
// setEfield(E)					Manipulieren des E-Felds via Vektor oder 3x Double
// setBfield(B)					Manipulieren des B-Felds via Vektor oder 3x Double
// setTimes(tstart, tout, tend)	Manipulation der Zeiten
// getGamma()					Berechne y-Faktor
// getVelocity()				Berechne Geschwindigkeitsvektor

void particle::print() const{
	cout << r(0) << "\t" << r(1) << "\t" << r(2) << "\t" << p(0) << "\t" << p(1) << "\t" << p(2) << endl; 
}

void particle::printFields() const{
	cout << Eww(0) << "\t" << Eww(1) << "\t" << Eww(2) << "\t" << Bww(0) << "\t" << Bww(1) << "\t" << Bww(2) << endl; 
}

void particle::setPosition(double rx, double ry, double rz){
	this-> r(0) = rx; this-> r(1) = ry; this-> r(2) = rz;
}

void particle::setPosition(vektor r){
	this-> r = r;
}

void particle::setMomentum(double px, double py, double pz){
	this-> p(0) = px; this-> p(1) = py; this-> p(2) = pz;
}

void particle::setMomentum(vektor p){
	this-> p = p;
}

void particle::setEfield(double Ewwx, double Ewwy, double Ewwz){
	this-> Eww(0) = Ewwx; this-> Eww(1) = Ewwy; this-> Eww(2) = Ewwz;
}

void particle::setEfield(vektor Eww){
	this-> Eww = Eww;
}

void particle::setBfield(double Bwwx, double Bwwy, double Bwwz){
	this-> Bww(0) = Bwwx; this-> Bww(1) = Bwwy; this-> Bww(2) = Bwwz;
}

void particle::setBfield(vektor Bww){
	this->Bww = Bww;
}

double particle::getGamma(){
	return sqrt(1.0+dot(p,p));
}

vektor particle::getVelocity(){
	double gamma = sqrt(1.0+dot(p,p));
	return p/(gamma*m);
}

double particle::getq(){
	return q;
}

double particle::getm(){
	return m;
}

// ALLGEMEINE FUNKTIONEN MIT PARTIKELN
// write(filename, teilchen, N, t, präzision, flag)			Schreibt einen Zeitschritt t mit N Teilchen in Datei mit bestimmten Nachkommastellen. flag = 0 leeren, flag = 1 append
// rungekutta4(teilchen, t, dt, dglr, dglp)					Führt einen Runge Kutta 4 Schritt für vorgegebene DGLs aus und schreibt r, p in Partikel
// rungekutta4halb(teilchen, t, dt, dglr, dglp)				Führt einen Schritt im Runge Kutta 4 Halbschrittverfahren für vorgegebene DGLs aus, schreibt r,p in Partikel und gibt einen Fehler zurück
// lorentzdglr(r, p, E, B, *r1, m, q, gamma, t)				Teilchenpusher DGL mit Rückgabewert Ort.
// lorentzdglp(r, p, E, B, *p1, m, q, gamma, t)				Teilchenpusher DGL mit Rückgabewert Impuls.

void write(std::string filename, particle* teilchen, int N, double t, int precision, bool append){
	if(append == 1){
		ofstream out(filename.c_str(),ios::app);
		out << std::fixed << std::setprecision(precision);
		out << t << " ";
		for(int i=0; i<N; i++){
			out << teilchen[i].r(0) << " " << teilchen[i].r(1) << " " << teilchen[i].r(2) << " " << teilchen[i].p(0) << " " << teilchen[i].p(1) << " " << teilchen[i].p(2) << " ";
		}
		out << endl;
		out.flush();
		out.close();
	}
	else{
		ofstream out(filename.c_str(),ios::trunc);
		out << std::fixed << std::setprecision(precision);
		out << t << " ";
		for(int i=0; i<N; i++){
			out << teilchen[i].r(0) << " " << teilchen[i].r(1) << " " << teilchen[i].r(2) << " " << teilchen[i].p(0) << " " << teilchen[i].p(1) << " " << teilchen[i].p(2) << " ";
		}
		out << endl;
		out.flush();
		out.close();
	}
}

void lorentztransformation(particle* teilchen, int N, double v0){
	
	//Variablen aus Particle
	vektor r, p, v, Eww, Bww;
	double t;
	
	//Variablen zum Rechnen
	vektor LEww, LBww;
	double Lt, gamma, gamma0;
	gamma0 = 1.0/sqrt(1.0 - v0*v0);

	for(int i=0; i<N; i++){
		r = teilchen[i].r;
		p = teilchen[i].p;
		Eww = teilchen[i].Eww;
		Bww = teilchen[i].Bww;
		gamma = teilchen[i].getGamma();
		t = teilchen[i].t;
		
		//Berechnen der Lorentztranformierten
		Lt = gamma0*(t - v0*r(0));

		r(0) = gamma0*(r(0) - v0*t);
		p(0) = gamma0*(p(0) - v0*gamma);

		LEww(0) = Eww(0);
		LEww(1) = gamma0*(Eww(1) - v0*Bww(2));
		LEww(2) = gamma0*(Eww(2) + v0*Bww(1));
		
		LBww(0) = Bww(0);
		LBww(1) = gamma0*(Bww(1) + v0*Eww(2));
		LBww(2) = gamma0*(Bww(2) - v0*Eww(1));

		//Beschreiben der Teilchen
		teilchen[i].r = r;
		teilchen[i].p = p;
		teilchen[i].Eww = LEww;
		teilchen[i].Bww = LBww;
		teilchen[i].t = Lt;
	}
}

double lorentzzeit(particle* teilchen, double v0){
	double t = teilchen->t;
	double x = teilchen->r(0);
	return (t-v0*x)/sqrt(1-v0*v0);
}

void rungekutta4(particle* teilchen, double prec, double v0, double tww,
	void(*dglr)(vektor*, vektor*, vektor*, vektor*, vektor*, double, double, double, double),
	void(*dglp)(vektor*, vektor*, vektor*, vektor*, vektor*, double, double, double, double)){
		
	//Aktueller Zustand des Teilchens
	vektor r = teilchen->r;
	vektor p = teilchen->p;
	vektor Eww = teilchen->Eww;
	vektor Bww = teilchen->Bww;
	double m = teilchen->getm();
	double q = teilchen->getq();
	double dt = teilchen->dt;
	double t = teilchen->t;
	
	//Hilfsvariablen
	double gamma, gammastart;				//Lorentzfaktor des Teilchens
	double gamma0 = 1.0/sqrt(1.0-v0*v0);	//Lorentzfaktor des Systems
	double tS = gamma0*(t+v0*r(0));			//Zeit in Laborsystem S
	double err = 0;
	double error = 0;
	vektor Eges = 0.0;
	vektor Bges = 0.0;

	//Initialisieren der K's und Ergebnisvektoren
	vektor K1r, K1p, K2r, K2p, K3r, K3p, K4r, K4p;
	vektor yr, yp, wr, wp, rhalb, yrhalb, phalb, yphalb;
	
	while(tS <= tww){
		gammastart = sqrt(1.0+dot(p,p));

		//Runge Kutta 4: Berechnen der K's
		extfelder(r, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t);
		dglr(&r, &p, &Eges, &Bges, &K1r, m, q, gammastart, t);
		dglp(&r, &p, &Eges, &Bges, &K1p, m, q, gammastart, t);
		wr = r + (dt/2.0)*K1r;
		wp = p + (dt/2.0)*K1p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt/2.0);
		dglr(&wr, &wp, &Eges, &Bges, &K2r, m, q, gamma, t+dt/2.0);
		dglp(&wr, &wp, &Eges, &Bges, &K2p, m, q, gamma, t+dt/2.0);
		wr = r + (dt/2.0)*K2r;	
		wp = p + (dt/2.0)*K2p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt/2.0);
		dglr(&wr, &wp, &Eges, &Bges, &K3r, m, q, gamma, t+dt/2.0);
		dglp(&wr, &wp, &Eges, &Bges, &K3p, m, q, gamma, t+dt/2.0);
		wr = r + dt*K3r;
		wp = p + dt*K3p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt);
		dglr(&wr, &wp, &Eges, &Bges, &K4r, m, q, gamma, t+dt);
		dglp(&wr, &wp, &Eges, &Bges, &K4p, m, q, gamma, t+dt);

		//Runge Kutta 4: Gewichten
		yr = r + (K1r + 2.0*K2r + 2.0*K3r + K4r)*dt/6.0;
		yp = p + (K1p + 2.0*K2p + 2.0*K3p + K4p)*dt/6.0;

		//Runge Kutta 4 halb: Berechnen der K's
		extfelder(r, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t);
		dglr(&r, &p, &Eges, &Bges, &K1r, m, q, gammastart, t);
		dglp(&r, &p, &Eges, &Bges, &K1p, m, q, gammastart, t);
		wr = r + (dt/4.0)*K1r;
		wp = p + (dt/4.0)*K1p;
		gamma = sqrt(1+dot(wp,wp));
		
		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt/4.0);
		dglr(&wr, &wp, &Eges, &Bges, &K2r, m, q, gamma, t+dt/4.0);
		dglp(&wr, &wp, &Eges, &Bges, &K2p, m, q, gamma, t+dt/4.0);
		wr = r + (dt/4.)*K2r;	
		wp = p + (dt/4.)*K2p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt/4.0);
		dglr(&wr, &wp, &Eges, &Bges, &K3r, m, q, gamma, t+dt/4.);
		dglp(&wr, &wp, &Eges, &Bges, &K3p, m, q, gamma, t+dt/4.);
		wr = r + (dt/2.0)*K3r;
		wp = p + (dt/2.0)*K3p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt/2.0);
		dglr(&wr, &wp, &Eges, &Bges, &K4r, m, q, gamma, t+dt/2.0);
		dglp(&wr, &wp, &Eges, &Bges, &K4p, m, q, gamma, t+dt/2.0);
	
		//Runge Kutta 4 halb : Gewichten
		rhalb = r + (K1r + 2.0*K2r + 2.0*K3r + K4r)*dt/12.0;
		phalb = p + (K1p + 2.0*K2p + 2.0*K3p + K4p)*dt/12.0;
		gamma = sqrt(1+dot(phalb,phalb));

		//Runge Kutta 4 halb: Berechnen der K's
		extfelder(rhalb, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt/2.0);
		dglr(&rhalb, &phalb, &Eges, &Bges, &K1r, m, q, gamma, t+dt/2.0);
		dglp(&rhalb, &phalb, &Eges, &Bges, &K1p, m, q, gamma, t+dt/2.0);
		wr = rhalb+(dt/4.0)*K1r;
		wp = phalb+(dt/4.0)*K1p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt*3.0/4.0);
		dglr(&wr, &wp, &Eges, &Bges, &K2r, m, q, gamma, t+dt*3.0/4.0);
		dglp(&wr, &wp, &Eges, &Bges, &K2p, m, q, gamma, t+dt*3.0/4.0);
		wr = rhalb+(dt/4.)*K2r;	
		wp = phalb+(dt/4.)*K2p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt*3.0/4.0);
		dglr(&wr, &wp, &Eges, &Bges, &K3r, m, q, gamma, t+dt*3.0/4.0);
		dglp(&wr, &wp, &Eges, &Bges, &K3p, m, q, gamma, t+dt*3.0/4.0);
		wr = rhalb+(dt/2.0)*K3r;
		wp = phalb+(dt/2.0)*K3p;
		gamma = sqrt(1+dot(wp,wp));

		extfelder(wr, &Eww, &Bww, &Eges, &Bges, gamma0, v0, t+dt);
		dglr(&wr, &wp, &Eges, &Bges, &K4r, m, q, gamma, t+dt);
		dglp(&wr, &wp, &Eges, &Bges, &K4p, m, q, gamma, t+dt);

		//Runge Kutta 4 halb : Gewichten
		rhalb += (K1r + 2.0*K2r + 2.0*K3r + K4r)*dt/12.0;
		phalb += (K1p + 2.0*K2p + 2.0*K3p + K4p)*dt/12.0;

		//Berechnen des Fehlers
		error = abs(yr(0)-rhalb(0));
		error = max(error,abs(yr(1)-rhalb(1)));
		error = max(error,abs(yr(2)-rhalb(2)));
		error = max(error,abs(yp(0)-phalb(0)));
		error = max(error,abs(yp(1)-phalb(1)));
		error = max(error,abs(yp(2)-phalb(2)));
		error /= 15.0;

		//Überschreiben der Orte und des Impulse
		r = rhalb + (rhalb - yr)/15.0;
		p = phalb + (phalb - yp)/15.0;

		t += dt;
		tS = gamma0*(t+v0*r(0));

		dt = min(dt*pow(prec/error,0.2),0.01);
	}
		
	//Schreiben der Orte und des Impulse in Teilchen
	teilchen->r = r;
	teilchen->p = p;
	teilchen->t = t;
	teilchen->dt = dt;
}

void lorentzdglr(vektor* r, vektor* p, vektor* Eges, vektor* Bges, vektor* r1, double m, double q, double gamma, double t){
	*r1 = *p/gamma;
}

void lorentzdglp(vektor* r, vektor* p, vektor* Eges, vektor* Bges, vektor* p1, double m, double q, double gamma, double t){
	*p1 = q*(*Eges)+(q/gamma)*cross(*p,*Bges);
}

void wechselwirkung(particle* teilchen, int N){
	vektor Eij, Rij, ri, rj;
	double qi, qj;

	for(int i=0; i<N; i++) teilchen[i].Eww = 0.0;

	for(int i=0; i<N; i++){
		qi = teilchen[i].getq();
		ri = teilchen[i].r;		
		for(int j=0; j<i; j++){
			rj = teilchen[j].r;
			qj = teilchen[j].getq();
			Rij = ri-rj;
			Eij = Rij * pow(dot(Rij,Rij),-3.0/2.0);
			teilchen[i].Eww += qj*Eij;
			teilchen[j].Eww -= qi*Eij;
		}
	}
}

void extfelder(vektor r, vektor* Eww, vektor* Bww, vektor* Eges, vektor* Bges, double gamma0, double v0, double t){
	vektor Eext, Bext;
	
	double vs = sqrt(1.0-(1.0/(50.0*50.0)));

	Eext(0) = ((1+vs)/4.0)*(gamma0*(r(0)+v0*t)-vs*gamma0*(t+v0*r(0)));
	Eext(1) = (gamma0*(1+v0)*r(1))/4.0;
	Eext(2) = (gamma0*(1+v0)*r(2))/4.0;
	Bext(0) = 0.0;
	Bext(1) = (gamma0*(1+v0)*r(2))/4.0;
	Bext(2) = (gamma0*(-1-v0)*r(1))/4.0;

	*Eges = *Eww + Eext;
	*Bges = *Bww + Bext;
}