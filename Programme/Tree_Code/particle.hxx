#ifndef PARTICLE_H
#define PARTICLE_H

// TEILCHENKLASSE PARTICLE
// Diese Klasse bildet, befüllt und verändert ein Teilchen mit folgenden Eigenschaften:
// r: Ortsvektor, p: Impulsvektor,
// E: Elektrisches Feld für Wechselwirkung, B: Magnetfeld für Wechselwirkung
// tstart: Anfangszeit, tout: Ausgabezeit, tend = Endzeit,
// m: Masse, q: Ladung

// KONSTRUKTOREN PARTICLE
// particle()										Standardkonstruktor
// particle(r,p,E,B,m,q, tstart, tout, tend)		Bildet aus Vektoren oder Doubles ein Teilchen
// particle(particle &P);							Copy-Konstruktor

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
// getq()						Gebe Ladung aus
// getm()						Gebe Masse aus

typedef blitz::TinyVector<double,3> vektor;

class particle{
  public:
	particle();
    particle(double rx, double ry, double rz, double px, double py, double pz, 
		double Ewwx, double Ewwy, double Ewwz, double Bwwx, double Bwwy, double Bz, 
		const double m, const double q);
	particle(vektor r, vektor p, vektor Eww, vektor Bww, const double m, const double q);
	particle(const particle &P);
    void print() const;
	void printFields() const;
	void setPosition(vektor r);
	void setPosition(double rx, double ry, double rz);
	void setMomentum(vektor p);
	void setMomentum(double px, double py, double pz);
	void setEfield(double Ewwx, double Ewwy, double Ewwz);
	void setEfield(vektor Eww);
	void setBfield(double Bwwx, double Bwwy, double Bwwz);
	void setBfield(vektor Bww);
	void setTimes(double t, double dt);
	double getGamma();
	double getq();
	double getm();
	vektor getVelocity();
	vektor r, p, Eww, Bww;
private:
    double m, q; 
};

// ALLGEMEINE FUNKTIONEN MIT PARTIKELN
// write(filename, teilchen, N, t, präzision, flag)			Schreibt einen Zeitschritt t mit N Teilchen in Datei mit bestimmten Nachkommastellen. flag = 0 leeren, flag = 1 append
// rungekutta4(teilchen, t, dt, dglr, dglp)					Führt einen Runge Kutta 4 Schritt für vorgegebene DGLs aus und schreibt r, p in Partikel
// rungekutta4halb(teilchen, t, dt, dglr, dglp)				Führt einen Schritt im Runge Kutta 4 Halbschrittverfahren für vorgegebene DGLs aus, schreibt r,p in Partikel und gibt einen Fehler zurück
// lorentzdglr(r, p, E, B, *fr, m, q, gamma, t)				Teilchenpusher DGL mit Rückgabewert Ort.
// lorentzdglp(r, p, E, B, *fp, m, q, gamma, t)				Teilchenpusher DGL mit Rückgabewert Impuls.

void write(std::string filename, particle* teilchen, int N, double t, int precision, bool append);
void rungekutta4(particle* teilchen, double prec, double v0, double tend,
	void(*DGL)(vektor*, vektor*, vektor*, vektor*, vektor*, double, double, double, double));
void lorentzdglr(vektor* r, vektor* p, vektor* Eges, vektor* Bges, vektor* r1, double m, double q, double gamma, double t);
void lorentzdglp(vektor* r, vektor* p, vektor* Eges, vektor* Bges, vektor* p1, double m, double q, double gamma, double t);
void wechselwirkung(particle* teilchen, int N);
void extfelder(vektor r, vektor* Eww, vektor* Bww, vektor* Eges, vektor* Bges, double gamma0, double v0, double t);

#endif