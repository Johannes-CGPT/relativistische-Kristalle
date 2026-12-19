// Datei:   rf_tools.cxx
// Datum:   19.12.2026
// Bezug:   RF_solver.cxx
//
// Physik (siehe Ruhesystem-Modell/rest_frame_model.tex):
//   Hamiltonfunktion in S' (Eigenzeit tau, Einheiten k_p^-1, omega_p^-1, m_e c):
//     H' = sum_i [ gamma'_i + Kperp/2 (x_i^2 + y_i^2) + Kpar/2 s_i^2 ]
//        + sum_{i<j} Lambda/2 * ( 2 - v_i.v_j - (v_i.n)(v_j.n) ) / r_ij          (Darwin)
//   mit Kperp = gamma0 (1+beta0)/4,  Kpar = mu/2 - a0^2,  mu = gamma0 (1 - beta0 V0),  a0 = -xi_c/2.
//   Die Wechselwirkung hat dieselbe Form wie H in WW_tools::calc_H (dort Lambda_WW = Lambda/2),
//   wird jetzt aber in S' ausgewertet, wo v' << 1 gilt.
//   Zusaetzlich wirkt das magnetische Bubblefeld in S', B' = Kperp (0, y, -x) im Layout (s,x,y),
//   als Lorentzkraft -rdot x B' auf die Elektronen (q = -1). Es leistet keine Arbeit, H' bleibt erhalten.
//=================================================================================
#include "rf_tools.hxx"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <omp.h>

static const double PI  = 3.14159265358979323846;
static const double R_E = 2.8179403262e-15;		// klassischer Elektronenradius [m]
static const double MEC2_MEV = 0.51099895;		// m_e c^2 [MeV]

//=================================================================================
// IniFile
//=================================================================================
static std::string trim(const std::string& s)
{
	size_t a = s.find_first_not_of(" \t\r\n");
	if (a == std::string::npos) return "";
	size_t b = s.find_last_not_of(" \t\r\n");
	return s.substr(a, b - a + 1);
}

IniFile::IniFile(const std::string& filename)
{
	std::ifstream in(filename);
	if (!in) {
		std::cerr << "Fehler: ini-Datei " << filename << " kann nicht gelesen werden." << std::endl;
		std::exit(1);
	}
	std::string line;
	while (std::getline(in, line)) {
		size_t c = line.find('#');
		if (c != std::string::npos) line = line.substr(0, c);
		size_t e = line.find('=');
		if (e == std::string::npos) continue;
		std::string k = trim(line.substr(0, e));
		std::string v = trim(line.substr(e + 1));
		if (!k.empty()) { kv[k] = v; used[k] = false; }
	}
}

double IniFile::get(const std::string& key, double def) const
{
	auto it = kv.find(key);
	if (it == kv.end() || it->second.empty()) return def;
	used[key] = true;
	return std::stod(it->second);
}

int IniFile::geti(const std::string& key, int def) const
{
	return int(std::lround(get(key, double(def))));
}

std::string IniFile::gets(const std::string& key, const std::string& def) const
{
	auto it = kv.find(key);
	if (it == kv.end()) return def;
	used[key] = true;
	return it->second;
}

void IniFile::print_unused() const
{
	for (const auto& u : used)
		if (!u.second) std::cerr << "Warnung: unbekannter Parameter '" << u.first << "' wird ignoriert." << std::endl;
}

//=================================================================================
// Model
//=================================================================================
void Model::setup(const IniFile& ini)
{
	lambda_p_um = ini.get("lambda_p_um", 100.0);
	gamma0      = ini.get("gamma0", 0.0);
	if (gamma0 <= 0.0) {
		double p0 = ini.get("p0_MeV", 125.0);
		gamma0 = std::sqrt(1.0 + (p0 / MEC2_MEV) * (p0 / MEC2_MEV));
	}
	beta0 = std::sqrt(1.0 - 1.0 / (gamma0 * gamma0));
	double one_m_beta0 = 1.0 / (gamma0 * gamma0 * (1.0 + beta0));

	// Bubble-Phasengeschwindigkeit: gamma_b = 0 -> V0 = 1, gamma_b < 0 -> V0 = beta0 (phasenstarr)
	double gamma_b = ini.get("gamma_b", 0.0);
	double one_m_V0;
	if (gamma_b == 0.0)     { V0 = 1.0;   one_m_V0 = 0.0; }
	else if (gamma_b < 0.0) { V0 = beta0; one_m_V0 = one_m_beta0; }
	else {
		V0 = std::sqrt(1.0 - 1.0 / (gamma_b * gamma_b));
		one_m_V0 = 1.0 / (gamma_b * gamma_b * (1.0 + V0));
	}

	xi_c     = ini.get("xi_c", 0.0);
	dim      = ini.geti("dim", 2);
	darwin   = ini.geti("darwin", 1) != 0;
	magnetic = ini.geti("magnetic", 1) != 0;

	double kp    = 2.0 * PI / (lambda_p_um * 1.0e-6);
	Lambda_exact = kp * R_E;
	std::string coupling = ini.gets("coupling", "exact");
	if (coupling == "exact")           Lambda = Lambda_exact;
	else if (coupling == "darwin_lab") Lambda = Lambda_exact * gamma0 / 2.0;	// Laborsystem-Darwin wie POP 2017
	else {
		std::cerr << "Fehler: coupling muss 'exact' oder 'darwin_lab' sein." << std::endl;
		std::exit(1);
	}

	mu    = gamma0 * (one_m_beta0 + beta0 * one_m_V0);	// = gamma0 (1 - beta0 V0) ohne Ausloeschung
	a0    = -xi_c / 2.0;
	Kperp = gamma0 * (1.0 + beta0) / 4.0;
	Kpar  = mu / 2.0 - a0 * a0;
	kappa = Kpar / Kperp;
	a_s   = std::cbrt(Lambda / Kperp);
	nm_per_unit = lambda_p_um * 1000.0 / (2.0 * PI);
}

void Model::print(std::ostream& os) const
{
	double omega_p = 2.0 * PI * 2.99792458e8 / (lambda_p_um * 1.0e-6);
	double Tperp_lab = 2.0 * PI / std::sqrt(Kperp) * gamma0 / omega_p;
	os << std::setprecision(6);
	os << "# Modell im Ruhesystem S'\n";
	os << "#   lambda_p      = " << lambda_p_um << " um   (1 k_p^-1 = " << nm_per_unit << " nm)\n";
	os << "#   gamma0        = " << gamma0 << "   (p0 = " << gamma0 * beta0 * MEC2_MEV << " MeV/c)\n";
	os << "#   V0            = " << std::setprecision(12) << V0 << std::setprecision(6) << "\n";
	os << "#   xi_c          = " << xi_c << " k_p^-1,  a0 = " << a0 << "\n";
	os << "#   Lambda        = " << Lambda << "   (exakt k_p r_e = " << Lambda_exact << ")\n";
	os << "#   mu            = " << mu << "\n";
	os << "#   Kperp         = " << Kperp << "\n";
	os << "#   Kpar          = " << Kpar << "   (mu/2 = " << mu / 2.0 << ", Bell-Term a0^2 = " << a0 * a0 << ")\n";
	os << "#   Kpar/Kperp    = " << kappa << "   (Aspektverhaeltnis omega_perp/omega_par = " << (Kpar > 0 ? std::sqrt(1.0 / kappa) : 0.0) << ")\n";
	os << "#   a_s           = " << a_s << " k_p^-1 = " << a_s * nm_per_unit << " nm   ((Lambda/Kperp)^(1/3))\n";
	os << "#   T_perp (Labor)= " << Tperp_lab * 1e12 << " ps\n";
	if (Kpar > 0)
		os << "#   T_par  (Labor)= " << 2.0 * PI / std::sqrt(Kpar) * gamma0 / omega_p * 1e12 << " ps\n";
	os << "#   dim = " << dim << ", darwin = " << darwin << ", magnetic = " << magnetic << "\n";
}

//=================================================================================
// Hilfsfunktionen
//=================================================================================
double gamma_of(const double* p)
{
	return std::sqrt(1.0 + p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
}

double expm1_gamma(const double* p)
{
	double p2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
	return p2 / (1.0 + std::sqrt(1.0 + p2));
}

// Entelektrisierungsfaktor L_z eines gestreckten Rotationsellipsoids mit q = a/c < 1
static double Lz_prolate(double q)
{
	double e  = std::sqrt(1.0 - q * q);
	if (e < 1e-4) return 1.0 / 3.0 - 2.0 * e * e / 15.0;
	double at = std::log((1.0 + e) / q);			// atanh(e)
	return q * q / (e * e * e) * (at - e);
}

void spheroid_axes(int N, const Model& M, double& a, double& c)
{
	if (M.dim == 2) {
		a = std::cbrt(3.0 * PI * M.Lambda * N / (4.0 * M.Kperp));		// Scheibenradius
		c = 0.0;
		return;
	}
	double n = (2.0 * M.Kperp + M.Kpar) / (4.0 * PI * M.Lambda);
	if (M.kappa >= 1.0) {
		a = c = std::cbrt(3.0 * N / (4.0 * PI * n));
		return;
	}
	// Kraftgleichgewicht im Inneren: K_k = 4 pi Lambda n L_k  ->  L_z/L_perp = kappa
	double lo = -40.0, hi = 0.0;		// log q
	for (int it = 0; it < 200; it++) {
		double mid = 0.5 * (lo + hi);
		double Lz  = Lz_prolate(std::exp(mid));
		double ratio = 2.0 * Lz / (1.0 - Lz);
		if (ratio > M.kappa) hi = mid; else lo = mid;
	}
	double q = std::exp(0.5 * (lo + hi));
	a = std::cbrt(3.0 * N * q / (4.0 * PI * n));
	c = a / q;
}

void init_random(std::vector<double>& y, int N, const Model& M, unsigned long seed)
{
	y.assign(6 * N, 0.0);
	double a, c;
	spheroid_axes(N, M, a, c);
	std::mt19937_64 gen(seed);
	std::uniform_real_distribution<double> U(-1.0, 1.0);
	for (int i = 0; i < N; i++) {
		double u, v, w;
		do {
			u = U(gen); v = U(gen); w = (M.dim == 3) ? U(gen) : 0.0;
		} while (u * u + v * v + w * w > 1.0);
		y[6 * i + 3] = (M.dim == 3) ? w * c : 0.0;
		y[6 * i + 4] = u * a;
		y[6 * i + 5] = v * a;
	}
}

bool read_last_state(const std::string& file, std::vector<double>& y, int N, double& t, double& H)
{
	std::ifstream in(file);
	if (!in) return false;
	std::string line, last;
	while (std::getline(in, line))
		if (!trim(line).empty() && trim(line)[0] != '#') last = line;
	std::istringstream ss(last);
	y.assign(6 * N, 0.0);
	if (!(ss >> t >> H)) return false;
	for (int i = 0; i < 6 * N; i++)
		if (!(ss >> y[i])) return false;
	return true;
}

void add_thermal(std::vector<double>& y, int N, const Model& M, double sigma_pperp, double sigma_delta, unsigned long seed)
{
	std::mt19937_64 gen(seed + 7919);
	std::normal_distribution<double> G(0.0, 1.0);
	double mean[3] = {0.0, 0.0, 0.0};
	for (int i = 0; i < N; i++) {
		// p_perp ist invariant unter dem Boost; v'_par ~ delta (relative Energieabweichung)
		double d = sigma_delta * G(gen);
		d = std::max(-0.9, std::min(0.9, d));
		y[6 * i + 0] = (M.dim == 3) ? d / std::sqrt(1.0 - d * d) : 0.0;
		y[6 * i + 1] = sigma_pperp * G(gen);
		y[6 * i + 2] = sigma_pperp * G(gen);
		for (int k = 0; k < 3; k++) mean[k] += y[6 * i + k] / N;
	}
	for (int i = 0; i < N; i++)
		for (int k = 0; k < 3; k++) y[6 * i + k] -= mean[k];
}

//=================================================================================
// Statik
//=================================================================================
// rs: skalierte Orte (s,x,y) je Teilchen, Laenge 3N. Energie h in Einheiten Lambda/a_s,
// h = sum (x^2+y^2)/2 + kappa s^2/2 + sum_{i<j} 1/r.
double static_energy_forces(const std::vector<double>& rs, std::vector<double>& f, int N, const Model& M, int num_proc)
{
	const double kap = (M.dim == 3) ? M.kappa : 0.0;
	double h = 0.0;
	#pragma omp parallel for schedule(dynamic, 16) num_threads(num_proc) reduction(+:h)
	for (int i = 0; i < N; i++) {
		const double si = rs[3 * i], xi = rs[3 * i + 1], yi = rs[3 * i + 2];
		double fs = -kap * si, fx = -xi, fy = -yi;
		h += 0.5 * (xi * xi + yi * yi + kap * si * si);
		for (int j = 0; j < N; j++) {
			if (j == i) continue;
			double ds = si - rs[3 * j], dx = xi - rs[3 * j + 1], dy = yi - rs[3 * j + 2];
			double r2 = ds * ds + dx * dx + dy * dy;
			double r  = std::sqrt(r2);
			double ir3 = 1.0 / (r2 * r);
			fs += ds * ir3; fx += dx * ir3; fy += dy * ir3;
			if (j > i) h += 1.0 / r;
		}
		f[3 * i]     = (M.dim == 3) ? fs : 0.0;
		f[3 * i + 1] = fx;
		f[3 * i + 2] = fy;
	}
	return h;
}

// FIRE (Bitzek et al., PRL 97, 170201 (2006)) in skalierten Einheiten.
// Ersetzt das Gradientenverfahren mit Durchmesserkriterium aus Crys_scan/H_min.
int minimize_fire(std::vector<double>& y, int N, const Model& M, int maxiter, double ftol,
                  int num_proc, const std::string& outfile, int out_every)
{
	std::vector<double> x(3 * N), v(3 * N, 0.0), f(3 * N);
	for (int i = 0; i < N; i++)
		for (int k = 0; k < 3; k++) x[3 * i + k] = y[6 * i + 3 + k] / M.a_s;

	const double dtmax = 0.1, maxstep = 0.05, finc = 1.1, fdec = 0.5, alpha0 = 0.1, falpha = 0.99;
	const int Nmin = 5;
	double dt = 0.02, alpha = alpha0;
	int npos = 0;

	std::ofstream out;
	if (!outfile.empty()) { out.open(outfile); out << std::setprecision(12); }
	const double Eunit = M.Lambda / M.a_s;

	double h = static_energy_forces(x, f, N, M, num_proc);
	int it = 0;
	double fmax = 0.0;
	for (it = 0; it <= maxiter; it++) {
		fmax = 0.0;
		for (int k = 0; k < 3 * N; k++) fmax = std::max(fmax, std::fabs(f[k]));

		if (out.is_open() && (it % out_every == 0 || fmax < ftol || it == maxiter)) {
			std::vector<double> yy(6 * N, 0.0);
			for (int i = 0; i < N; i++)
				for (int k = 0; k < 3; k++) yy[6 * i + 3 + k] = x[3 * i + k] * M.a_s;
			write_line(out, it, h * Eunit, yy);
		}
		if (it % 1000 == 0)
			std::cout << "  FIRE " << it << ": h = " << std::setprecision(12) << h << "  max|F| = " << std::setprecision(3) << fmax << std::endl;
		if (fmax < ftol) break;
		if (it == maxiter) break;

		double P = 0.0, vn = 0.0, fn = 0.0;
		for (int k = 0; k < 3 * N; k++) { P += f[k] * v[k]; vn += v[k] * v[k]; fn += f[k] * f[k]; }
		if (P > 0.0) {
			if (++npos > Nmin) { dt = std::min(dt * finc, dtmax); alpha *= falpha; }
		} else {
			npos = 0; dt *= fdec; alpha = alpha0;
			for (int k = 0; k < 3 * N; k++) { x[k] -= 0.5 * dt * v[k]; v[k] = 0.0; }
		}
		// semi-implizites Euler + FIRE-Mischung
		for (int k = 0; k < 3 * N; k++) v[k] += dt * f[k];
		vn = 0.0; for (int k = 0; k < 3 * N; k++) vn += v[k] * v[k];
		vn = std::sqrt(vn); fn = std::sqrt(fn);
		if (fn > 0.0)
			for (int k = 0; k < 3 * N; k++) v[k] = (1.0 - alpha) * v[k] + alpha * vn * f[k] / fn;
		for (int i = 0; i < N; i++) {
			double d2 = 0.0;
			for (int k = 0; k < 3; k++) d2 += v[3 * i + k] * v[3 * i + k];
			double step = dt * std::sqrt(d2);
			double sc = (step > maxstep) ? maxstep / step : 1.0;
			for (int k = 0; k < 3; k++) x[3 * i + k] += sc * dt * v[3 * i + k];
		}
		h = static_energy_forces(x, f, N, M, num_proc);
	}
	std::cout << "  FIRE Ende nach " << it << " Iterationen: h = " << std::setprecision(12) << h
	          << "  max|F| = " << std::setprecision(3) << fmax << (fmax < ftol ? "  (konvergiert)" : "  (NICHT konvergiert)") << std::endl;

	for (int i = 0; i < N; i++)
		for (int k = 0; k < 3; k++) { y[6 * i + k] = 0.0; y[6 * i + 3 + k] = x[3 * i + k] * M.a_s; }
	return (fmax < ftol) ? it : -it;
}

//=================================================================================
// Dynamik
//=================================================================================
// Hamiltonsche Gleichungen: dr_i/dtau = dH'/dp_i,  dp_i/dtau = -dH'/dr_i - rdot_i x B'(r_i)
// Wechselwirkungsterme identisch mit WW_tools::calc_WW (dort mit Lambda_WW = Lambda/2),
// die dort fehlerhaft aufsummierte Kopplung an das externe Magnetfeld ist hier durch die
// explizite Lorentzkraft mit rdot ersetzt.
void rhs(const std::vector<double>& y, std::vector<double>& k, int N, const Model& M, int num_proc)
{
	const double L = M.Lambda, L2 = 0.5 * M.Lambda;
	#pragma omp parallel for schedule(dynamic, 16) num_threads(num_proc)
	for (int i = 0; i < N; i++) {
		const double* pi = &y[6 * i];
		const double* ri = &y[6 * i + 3];
		const double gi = gamma_of(pi);
		const double vi[3] = {pi[0] / gi, pi[1] / gi, pi[2] / gi};
		double dp[3] = {0.0, 0.0, 0.0}, dr[3] = {0.0, 0.0, 0.0};

		for (int j = 0; j < N; j++) {
			if (j == i) continue;
			const double* pj = &y[6 * j];
			const double* rj = &y[6 * j + 3];
			double d[3] = {ri[0] - rj[0], ri[1] - rj[1], ri[2] - rj[2]};
			double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
			double r  = std::sqrt(r2);
			double n[3] = {d[0] / r, d[1] / r, d[2] / r};
			if (!M.darwin) {
				for (int c = 0; c < 3; c++) dp[c] += L * n[c] / r2;
				continue;
			}
			double gj = gamma_of(pj);
			double vj[3] = {pj[0] / gj, pj[1] / gj, pj[2] / gj};
			double A  = vi[0] * vj[0] + vi[1] * vj[1] + vi[2] * vj[2];
			double Bi = vi[0] * n[0] + vi[1] * n[1] + vi[2] * n[2];
			double Bj = vj[0] * n[0] + vj[1] * n[1] + vj[2] * n[2];
			for (int c = 0; c < 3; c++) {
				dp[c] += L2 * ((2.0 - A - 3.0 * Bi * Bj) * n[c] + Bj * vi[c] + Bi * vj[c]) / r2;
				dr[c] -= L2 * (vj[c] - vi[c] * A + Bj * (n[c] - vi[c] * Bi)) / (gi * r);
			}
		}

		double rdot[3] = {vi[0] + dr[0], vi[1] + dr[1], vi[2] + dr[2]};
		double F[3] = {-M.Kpar * ri[0], -M.Kperp * ri[1], -M.Kperp * ri[2]};
		if (M.magnetic) {
			double B[3] = {0.0, M.Kperp * ri[2], -M.Kperp * ri[1]};
			F[0] -= rdot[1] * B[2] - rdot[2] * B[1];
			F[1] -= rdot[2] * B[0] - rdot[0] * B[2];
			F[2] -= rdot[0] * B[1] - rdot[1] * B[0];
		}
		for (int c = 0; c < 3; c++) {
			k[6 * i + c]     = dp[c] + F[c];
			k[6 * i + 3 + c] = rdot[c];
		}
		if (M.dim == 2) { k[6 * i + 0] = 0.0; k[6 * i + 3] = 0.0; }
	}
}

void rk4step(std::vector<double>& y, double dt, int N, const Model& M, int num_proc)
{
	const size_t n = y.size();
	std::vector<double> k1(n), k2(n), k3(n), k4(n), yt(n);
	rhs(y, k1, N, M, num_proc);
	for (size_t q = 0; q < n; q++) yt[q] = y[q] + 0.5 * dt * k1[q];
	rhs(yt, k2, N, M, num_proc);
	for (size_t q = 0; q < n; q++) yt[q] = y[q] + 0.5 * dt * k2[q];
	rhs(yt, k3, N, M, num_proc);
	for (size_t q = 0; q < n; q++) yt[q] = y[q] + dt * k3[q];
	rhs(yt, k4, N, M, num_proc);
	for (size_t q = 0; q < n; q++) y[q] += dt * (k1[q] + 2.0 * k2[q] + 2.0 * k3[q] + k4[q]) / 6.0;
}

double energy(const std::vector<double>& y, int N, const Model& M, int num_proc)
{
	double H = 0.0;
	#pragma omp parallel for schedule(dynamic, 16) num_threads(num_proc) reduction(+:H)
	for (int i = 0; i < N; i++) {
		const double* pi = &y[6 * i];
		const double* ri = &y[6 * i + 3];
		double gi = gamma_of(pi);
		H += expm1_gamma(pi) + 0.5 * M.Kperp * (ri[1] * ri[1] + ri[2] * ri[2]) + 0.5 * M.Kpar * ri[0] * ri[0];
		for (int j = i + 1; j < N; j++) {
			const double* pj = &y[6 * j];
			const double* rj = &y[6 * j + 3];
			double d[3] = {ri[0] - rj[0], ri[1] - rj[1], ri[2] - rj[2]};
			double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
			if (!M.darwin) { H += M.Lambda / r; continue; }
			double gj = gamma_of(pj);
			double A = 0.0, Bi = 0.0, Bj = 0.0;
			for (int c = 0; c < 3; c++) {
				A  += pi[c] * pj[c] / (gi * gj);
				Bi += pi[c] / gi * d[c] / r;
				Bj += pj[c] / gj * d[c] / r;
			}
			H += 0.5 * M.Lambda * (2.0 - A - Bi * Bj) / r;
		}
	}
	return H;
}

//=================================================================================
// Ruecktransformation und Auswertung
//=================================================================================
void to_lab(const std::vector<double>& yr, std::vector<double>& yl, int N, const Model& M)
{
	yl.assign(6 * N, 0.0);
	for (int i = 0; i < N; i++) {
		const double* p = &yr[6 * i];
		const double* r = &yr[6 * i + 3];
		double g = gamma_of(p);
		// Ereignis zur gemeinsamen Laborzeit t = gamma0*tau liegt in S' bei tau - beta0*s'
		double dtau = -M.beta0 * r[0];
		double rc[3] = {r[0] + dtau * p[0] / g, r[1] + dtau * p[1] / g, r[2] + dtau * p[2] / g};
		yl[6 * i + 0] = M.gamma0 * (p[0] + M.beta0 * g);
		yl[6 * i + 1] = p[1];
		yl[6 * i + 2] = p[2];
		yl[6 * i + 3] = M.xi_c + rc[0] / M.gamma0;
		yl[6 * i + 4] = rc[1];
		yl[6 * i + 5] = rc[2];
	}
}

void nn_stats(const std::vector<double>& y, int N, int num_proc, double& mean_nn, double& diam)
{
	double sum = 0.0, dmax = 0.0;
	#pragma omp parallel for schedule(dynamic, 16) num_threads(num_proc) reduction(+:sum) reduction(max:dmax)
	for (int i = 0; i < N; i++) {
		double mn = 1e300, mx = 0.0;
		for (int j = 0; j < N; j++) {
			if (j == i) continue;
			double d2 = 0.0;
			for (int c = 0; c < 3; c++) { double d = y[6 * i + 3 + c] - y[6 * j + 3 + c]; d2 += d * d; }
			mn = std::min(mn, d2); mx = std::max(mx, d2);
		}
		sum += std::sqrt(mn);
		dmax = std::max(dmax, std::sqrt(mx));
	}
	mean_nn = sum / N;
	diam = dmax;
}

void write_line(std::ostream& os, double t, double H, const std::vector<double>& y)
{
	os << t << " " << H;
	for (double v : y) os << " " << v;
	os << "\n";
}
