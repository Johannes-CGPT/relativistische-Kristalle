// Prueft rhs() gegen numerische Ableitungen von energy():
//   dr/dtau = dH'/dp  und  dp/dtau = -dH'/dr  (ohne Magnetfeld)
//   sowie dH'/dtau = 0 mit Magnetfeld.
// Aufruf: test_grad   (keine Argumente)
#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include "../rf_tools.hxx"

int main()
{
	{ std::ofstream f("test_grad.ini"); f << "p0_MeV = 125\nlambda_p_um = 100\ndim = 3\ngamma_b = 50\nxi_c = 0.01\n"; }
	IniFile ini("test_grad.ini");
	Model M; M.setup(ini);
	const int N = 12;
	std::vector<double> y(6 * N);
	std::mt19937_64 g(3);
	std::normal_distribution<double> G(0.0, 1.0);
	for (int i = 0; i < N; i++) {
		for (int c = 0; c < 3; c++) y[6 * i + c] = 0.05 * G(g);			// v' ~ 0.05
		for (int c = 0; c < 3; c++) y[6 * i + 3 + c] = 3.0 * M.a_s * G(g);
	}
	double worst_p = 0.0, worst_r = 0.0, maxp = 0.0, maxr = 0.0;
	for (int pass = 0; pass < 2; pass++) {
		M.magnetic = false;
		std::vector<double> k(6 * N);
		rhs(y, k, N, M, 1);
		for (int q = 0; q < 6 * N; q++) {
			bool isp = (q % 6) < 3;
			double h = isp ? 1e-6 : 1e-6 * M.a_s;
			std::vector<double> yp = y, ym = y;
			yp[q] += h; ym[q] -= h;
			double dH = (energy(yp, N, M, 1) - energy(ym, N, M, 1)) / (2 * h);
			if (isp) {   // dr/dtau = +dH/dp
				double ref = k[q + 3];
				worst_p = std::max(worst_p, std::fabs(ref - dH)); maxp = std::max(maxp, std::fabs(ref));
			} else {     // dp/dtau = -dH/dr
				double ref = k[q - 3];
				worst_r = std::max(worst_r, std::fabs(ref + dH)); maxr = std::max(maxr, std::fabs(ref));
			}
		}
		worst_p /= maxp; worst_r /= maxr;
		(void)pass;
		break;
	}
	// Energieerhaltung mit Magnetfeld: dH/dtau = sum dH/dy * ydot = 0
	M.magnetic = true;
	std::vector<double> k(6 * N);
	rhs(y, k, N, M, 1);
	double dHdt = 0.0, scale = 0.0;
	for (int q = 0; q < 6 * N; q++) {
		bool isp = (q % 6) < 3;
		double h = isp ? 1e-6 : 1e-6 * M.a_s;
		std::vector<double> yp = y, ym = y;
		yp[q] += h; ym[q] -= h;
		double dH = (energy(yp, N, M, 1) - energy(ym, N, M, 1)) / (2 * h);
		dHdt += dH * k[q];
		scale += std::fabs(dH * k[q]);
	}
	std::printf("max. Fehler/max. Betrag dr/dtau vs dH/dp : %.2e\n", worst_p);
	std::printf("max. Fehler/max. Betrag dp/dtau vs -dH/dr: %.2e\n", worst_r);
	std::printf("dH/dtau mit Magnetfeld (relativ)  : %.2e\n", std::fabs(dHdt) / scale);
	bool ok = worst_p < 1e-5 && worst_r < 1e-5 && std::fabs(dHdt) / scale < 1e-6;
	std::printf(ok ? "TEST BESTANDEN\n" : "TEST FEHLGESCHLAGEN\n");
	return ok ? 0 : 1;
}
