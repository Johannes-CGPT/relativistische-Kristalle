#define NAME  "RF_solver.cxx"
#define DATUM "19.12.2026"
//==================================================================
// Beschreibung:
//		Darwin-Modell aus Crys_scan/WW_tools, umgebaut auf das Ruhesystem S' des Bunches.
//		Grundlage: Ruhesystem-Modell/rest_frame_model.tex.
//
//		Ablauf
//		------
//		1) Startverteilung: gleichverteilt im Kontinuums-Gleichgewichtsellipsoid (3D) bzw. in
//		   der Kontinuumsscheibe (2D), oder letzte Zeile einer frueheren Ausgabe (init_file).
//		2) Statik: Minimierung von H'_0 = sum Kperp/2 r_perp^2 + Kpar/2 s^2 + sum Lambda/r
//		   mit FIRE (ersetzt das Gradientenverfahren mit Durchmesserkriterium).
//		3) Dynamik (optional): thermische Startimpulse aus Emittanz/Energiebreite,
//		   RK4 in der Eigenzeit tau mit voller Darwin-Hamiltonfunktion und magnetischem Bubblefeld.
//		4) Ausgabe in S' und, zurueck transformiert, im Laborsystem zur gemeinsamen Laborzeit.
//
//		Ein-/ Ausgabe
//		-------------
//		Aufruf:  RF_solver <ini-Datei>
//		Dateien: <prefix>_min.dat   Minimierung     (Iteration, H'-N, 6N Werte in S')
//		         <prefix>_rest.dat  Dynamik in S'   (tau,       H'-N, 6N Werte)
//		         <prefix>_lab.dat   Dynamik im Labor (t_lab,    H'-N, 6N Werte)
//		         <prefix>.log       Parameter, Vorhersagen, Auswertung
//		Zeilenlayout wie Crys_scan: pro Teilchen (p_s, p_x, p_y, s, x, y), im Labor
//		(p_xi, p_x, p_y, xi, x, y) mit xi = Lage in der Bubble. Laengen in k_p^-1.
//==================================================================
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>

#include "rf_tools.hxx"

static const double PI = 3.14159265358979323846;

// beide Stroeme gleichzeitig beschreiben
struct Tee {
	std::ostream& a; std::ostream& b;
	template <class T> Tee& operator<<(const T& x) { a << x; b << x; return *this; }
	Tee& operator<<(std::ostream& (*f)(std::ostream&)) { a << f; b << f; return *this; }
};

int main(int argc, char* argv[])
{
	if (argc < 2) {
		std::cerr << "Aufruf: RF_solver <ini-Datei>" << std::endl;
		return 1;
	}
	IniFile ini(argv[1]);

	Model M;
	M.setup(ini);
	const int N               = ini.geti("N", 1000);
	const unsigned long seed  = (unsigned long)ini.geti("seed", 1);
	const int num_proc        = ini.geti("threads", omp_get_max_threads());
	const std::string prefix  = ini.gets("prefix", "run");
	const std::string init_file = ini.gets("init_file", "");
	const int min_maxiter     = ini.geti("min_maxiter", 200000);
	const double min_ftol     = ini.get("min_ftol", 1e-6);
	const int min_out_every   = ini.geti("min_out_every", 1000);
	const double t_end_lab    = ini.get("t_end_lab", 0.0);
	const double dt_frac      = ini.get("dt_frac", 0.005);
	const double out_lab      = ini.get("out_every_lab", 10.0);
	const double sigma_pperp  = ini.get("sigma_pperp", 0.0);
	const double sigma_delta  = ini.get("sigma_delta", 0.0);
	ini.print_unused();

	std::ofstream logf(prefix + ".log");
	Tee out{std::cout, logf};
	logf << std::setprecision(10);
	out << "# " << NAME << " (" << DATUM << "), ini = " << argv[1] << ", N = " << N << ", threads = " << num_proc << "\n";
	M.print(std::cout);
	M.print(logf);

	if (M.dim == 3 && M.Kpar <= 0.0) {
		out << "Fehler: Kpar <= 0, keine longitudinale Einschliessung (xi_c^2 >= 2 mu, Gl. 22). Abbruch." << std::endl;
		return 1;
	}

	// Vorhersagen des Kontinuumsmodells
	//==================================
	const double nm = M.nm_per_unit;
	double a_ax, c_ax;
	spheroid_axes(N, M, a_ax, c_ax);
	out << "# Vorhersagen (Kontinuum, ohne Fit)\n";
	out << "#   Paarabstand transversal d' = (2 Lambda/Kperp)^(1/3) = " << std::cbrt(2.0 * M.Lambda / M.Kperp) * nm << " nm\n";
	if (M.dim == 2) {
		double R = a_ax;
		double sigma0 = 2.0 * M.Kperp * R / (PI * PI * M.Lambda);
		double a_c = std::sqrt(2.0 / (std::sqrt(3.0) * sigma0));
		double sum = 0.0, norm = 0.0;
		const int nb = 4000;
		for (int b = 0; b < nb; b++) {
			double r = (b + 0.5) / nb * R;
			double sg = sigma0 * std::sqrt(1.0 - r * r / (R * R));
			double w = sg * 2.0 * PI * r;
			sum += w * std::sqrt(2.0 / (std::sqrt(3.0) * sg)); norm += w;
		}
		out << "#   Scheibe: Radius R = " << R * nm << " nm, Durchmesser " << 2.0 * R * nm << " nm\n";
		out << "#   NN-Abstand Mitte = " << a_c * nm << " nm, Teilchenmittel = " << sum / norm * nm << " nm\n";
	} else {
		double n_rest = (2.0 * M.Kperp + M.Kpar) / (4.0 * PI * M.Lambda);
		double kp = 2.0 * PI / (M.lambda_p_um * 1e-6);
		out << "#   Ellipsoid: a_perp = " << a_ax * nm << " nm, c'(S') = " << c_ax * nm << " nm, c(Labor) = " << c_ax / M.gamma0 * nm << " nm\n";
		out << "#   Dichte n' = " << n_rest * kp * kp * kp << " m^-3,  Labor n = gamma0 n' = " << M.gamma0 * n_rest * kp * kp * kp << " m^-3\n";
		out << "#   Kette stabil fuer N < N_c ~ (2.53/kappa)^(1/1.73) = " << std::pow(2.53 / M.kappa, 1.0 / 1.73) << "\n";
	}
	out << std::endl;

	// Startverteilung
	//================
	std::vector<double> y;
	double t0 = 0.0, Hdummy = 0.0;
	if (!init_file.empty()) {
		if (!read_last_state(init_file, y, N, t0, Hdummy)) {
			out << "Fehler: init_file " << init_file << " enthaelt keinen Zustand mit N = " << N << " Teilchen." << std::endl;
			return 1;
		}
		out << "# Start aus " << init_file << "\n";
		t0 = 0.0;
	} else {
		init_random(y, N, M, seed);
	}

	// Statik
	//=======
	if (min_maxiter > 0) {
		out << "# Minimierung von H'_0 (FIRE), ftol = " << min_ftol << " in Einheiten Lambda/a_s^2" << std::endl;
		double wt = omp_get_wtime();
		int it = minimize_fire(y, N, M, min_maxiter, min_ftol, num_proc, prefix + "_min.dat", min_out_every);
		out << "#   Iterationen: " << std::abs(it) << (it >= 0 ? " (konvergiert)" : " (NICHT konvergiert)")
		    << ", Rechenzeit " << omp_get_wtime() - wt << " s\n";
	}
	{
		std::vector<double> yl;
		to_lab(y, yl, N, M);
		double mnn, dia, mnn_r, dia_r;
		nn_stats(yl, N, num_proc, mnn, dia);
		nn_stats(y, N, num_proc, mnn_r, dia_r);
		out << "# Gleichgewicht: H'_0 = " << std::setprecision(10) << energy(y, N, M, num_proc) << std::setprecision(6) << "\n";
		out << "#   Labor: mittlerer NN-Abstand = " << mnn * nm << " nm, Durchmesser (max. Abstand) = " << dia * nm << " nm\n";
		out << "#   S'   : mittlerer NN-Abstand = " << mnn_r * nm << " nm, Durchmesser = " << dia_r * nm << " nm\n";
		if (M.dim == 3) {
			double smin = 1e300, smax = -1e300, rmax = 0.0;
			for (int i = 0; i < N; i++) {
				smin = std::min(smin, y[6 * i + 3]); smax = std::max(smax, y[6 * i + 3]);
				rmax = std::max(rmax, std::hypot(y[6 * i + 4], y[6 * i + 5]));
			}
			out << "#   Ausdehnung: r_perp,max = " << rmax * nm << " nm, Laenge in S' = " << (smax - smin) * nm
			    << " nm, im Labor = " << (smax - smin) / M.gamma0 * nm << " nm\n";
		}
		out << std::endl;
	}

	// Dynamik
	//========
	if (t_end_lab > 0.0) {
		add_thermal(y, N, M, sigma_pperp, sigma_delta, seed);
		const double Tperp = 2.0 * PI / std::sqrt(M.Kperp);	// Eigenzeit
		const double dt = dt_frac * Tperp;
		const double tau_end = t_end_lab / M.gamma0;
		const double tau_out = out_lab / M.gamma0;
		const long nsteps = long(std::ceil(tau_end / dt));
		out << "# Dynamik: t_end(Labor) = " << t_end_lab << " = " << t_end_lab / (Tperp * M.gamma0)
		    << " Betatronperioden, dt = " << dt << " (Eigenzeit), " << nsteps << " Schritte\n";
		out << "#   sigma_pperp = " << sigma_pperp << " m_e c (v'_perp), sigma_delta = " << sigma_delta << " (v'_par)\n";

		std::ofstream fr(prefix + "_rest.dat"), fl(prefix + "_lab.dat");
		fr << std::setprecision(12); fl << std::setprecision(12);
		std::vector<double> yl;

		double E0 = energy(y, N, M, num_proc), maxdrift = 0.0;
		double tau = 0.0, next_out = 0.0;
		double wt = omp_get_wtime();
		out << "#   t_lab  H'-N  rel.Drift  NN(Labor)[nm]" << std::endl;
		for (long st = 0; st <= nsteps; st++) {
			if (tau >= next_out - 1e-12 * tau_out || st == nsteps) {
				double E = energy(y, N, M, num_proc);
				double drift = std::fabs(E - E0) / std::fabs(E0);
				maxdrift = std::max(maxdrift, drift);
				to_lab(y, yl, N, M);
				write_line(fr, tau, E, y);
				write_line(fl, tau * M.gamma0, E, yl);
				double mnn, dia;
				nn_stats(yl, N, num_proc, mnn, dia);
				out << "    " << tau * M.gamma0 << "  " << std::setprecision(10) << E << std::setprecision(4)
				    << "  " << drift << "  " << mnn * nm << std::setprecision(6) << std::endl;
				next_out += tau_out;
			}
			if (st == nsteps) break;
			rk4step(y, dt, N, M, num_proc);
			tau += dt;
		}
		out << "#   max. relative Energiedrift = " << maxdrift << ", Rechenzeit " << omp_get_wtime() - wt << " s" << std::endl;
	}
	return 0;
}
