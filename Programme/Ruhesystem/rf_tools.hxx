// Datei:   rf_tools.hxx
// Datum:   19.12.2026
// Bezug:   RF_solver.cxx (Darwin-Modell im Ruhesystem S' des Bunches)
//
// Abgeleitet aus WW/WW_tools (JT, 2013). Unterschiede:
//   - Rechnung im momentanen Ruhesystem S' des Bunchzentrums statt im Laborsystem
//   - externe Felder: Lorentz-transformierte Bubblefelder (Kostyukov-Modell)
//   - keine Blitz++-Abhaengigkeit, nur C++17 + OpenMP
//
// Datenlayout wie im alten Code: pro Teilchen 6 Eintraege
//   y[6i+0..2] = (p_s, p_x, p_y),  y[6i+3..5] = (s, x, y)
// s ist die longitudinale Koordinate (alter Code: xi), x,y transversal.
// Einheiten: Laenge k_p^-1, Zeit omega_p^-1 (Eigenzeit in S'), Impuls m_e c.
//=================================================================================
#pragma once

#include <map>
#include <string>
#include <vector>

//======================
// Eingabe
//======================
class IniFile {
public:
	explicit IniFile(const std::string& filename);
	double      get(const std::string& key, double def) const;
	int         geti(const std::string& key, int def) const;
	std::string gets(const std::string& key, const std::string& def) const;
	void        print_unused() const;
private:
	std::map<std::string, std::string> kv;
	mutable std::map<std::string, bool> used;
};

//======================
// Modellparameter in S'
//======================
struct Model {
	// Eingabe
	double lambda_p_um;		// Plasmawellenlaenge [um]
	double gamma0;			// Lorentzfaktor des Bunchzentrums
	double beta0;
	double V0;				// Phasengeschwindigkeit der Bubble
	double xi_c;			// Lage des Bunchzentrums in der Bubble [k_p^-1]
	int    dim;				// 2: Scheibe (s = 0), 3: volle 3D-Rechnung
	bool   darwin;			// Darwin-Terme (O(v'^2)) an/aus
	bool   magnetic;		// magnetisches Bubblefeld in S' an/aus

	// abgeleitet
	double Lambda;			// Kopplung k_p r_e (ggf. modifiziert, siehe coupling)
	double Lambda_exact;	// k_p r_e
	double mu;				// gamma0 (1 - beta0 V0)
	double a0;				// Eigenbeschleunigung des Bezugselektrons, -xi_c/2
	double Kperp;			// gamma0 (1 + beta0)/4
	double Kpar;			// mu/2 - a0^2  (inkl. Bell-Term)
	double kappa;			// Kpar/Kperp
	double a_s;				// Laengenskala (Lambda/Kperp)^(1/3)
	double nm_per_unit;		// 1 k_p^-1 in nm

	void setup(const IniFile& ini);
	void print(std::ostream& os) const;
};

//======================
// Hilfsfunktionen
//======================
double gamma_of(const double* p);
double expm1_gamma(const double* p);			// gamma - 1 ohne Ausloeschung

// Gleichfoermig gefuelltes Rotationsellipsoid im anisotropen harmonischen Fallenpotential
// (Kontinuumsloesung): liefert transversale Halbachse a und longitudinale Halbachse c.
void spheroid_axes(int N, const Model& M, double& a, double& c);

void init_random(std::vector<double>& y, int N, const Model& M, unsigned long seed);
bool read_last_state(const std::string& file, std::vector<double>& y, int N, double& t, double& H);
void add_thermal(std::vector<double>& y, int N, const Model& M, double sigma_pperp, double sigma_delta, unsigned long seed);

//======================
// Statik: Energieminimierung (skalierte Einheiten r~ = r/a_s, Energie in Lambda/a_s)
//======================
double static_energy_forces(const std::vector<double>& rs, std::vector<double>& f, int N, const Model& M, int num_proc);
int    minimize_fire(std::vector<double>& y, int N, const Model& M, int maxiter, double ftol,
                     int num_proc, const std::string& outfile, int out_every);

//======================
// Dynamik: Hamiltonsche Bewegungsgleichungen in S'
//======================
void   rhs(const std::vector<double>& y, std::vector<double>& k, int N, const Model& M, int num_proc);
void   rk4step(std::vector<double>& y, double dt, int N, const Model& M, int num_proc);
double energy(const std::vector<double>& y, int N, const Model& M, int num_proc);	// H' - N

//======================
// Ruecktransformation und Auswertung
//======================
// Laborschnappschuss zur gemeinsamen Laborzeit t = gamma0*tau. Ausgabe im Layout des alten Codes:
// (p_xi, p_x, p_y, xi, x, y) mit xi = Lage in der Bubble (xi_c + s'/gamma0).
void to_lab(const std::vector<double>& yr, std::vector<double>& yl, int N, const Model& M);
void nn_stats(const std::vector<double>& y, int N, int num_proc, double& mean_nn, double& diam);
void write_line(std::ostream& os, double t, double H, const std::vector<double>& y);
