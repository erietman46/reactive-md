// Re-evaluates the toy models of Toy_model_generator_2.html with the Monte
// Carlo patch-distance histogram of fit_radial (histogram.hpp) instead of
// the page's Gauss-Legendre quadrature, and compares the two.
//
// Reduced units: sigma = epsilon = 1, T* = 1, patch distance a = 0.2 for
// every toy model. For each model the orientational average is
//
//   g0(R) = sum over s bins of P(s | R) exp(-U(R, s) / T),   W(R) = -T ln g0(R),
//
// with P(s | R) the histogram counts over the number of samples, and the
// observables follow the page exactly (its observables() function):
// the bond minimum R_b, D = -W(R_b) and the barrier top R_h, B = W(R_h) + 1
// (parabolic vertices on the grid, searched below 2^(1/6)), and
// K_n = 2 pi int_0^{R_h} R^2 g0(R) dR by the trapezoid rule.
//
// Usage: ./toy_eval [models.tsv] [samples per R] [output.tsv]

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "histogram.hpp"

const double kAnchor = 0.2;
const double kTemperature = 1.0;
const double kRStep = 0.005;  // the radial grid of fit_radial
const int kRadialPoints = 260;  // R up to 1.3, as on the page
const int kMaxBin = 65001;
const double kBinSize = 0.0001;

struct ToyModel {
	std::string switching, source;
	double D_target, B_target;
	double k0, delta, s_lo, s_hi, z_lo, z_hi;
	double D, B, R_h, K_n;  // the page's quadrature results
};

struct Observables {
	double R_b, D, R_h, B, K_n;
	bool has_barrier;
};

// The quintic smoothstep S(y) = 6y^5 - 15y^4 + 10y^3, flat outside [0, 1].
double smoothstep(double y) {
	if (y <= 0) return 0;
	if (y >= 1) return 1;
	return y * y * y * (10 + y * (-15 + 6 * y));
}

double pair_energy(const ToyModel& m, double R, double s) {
	double k = m.k0 + (1 - m.k0) * smoothstep((s - m.s_lo) / (m.s_hi - m.s_lo));
	double eps = m.delta + (1 - m.delta) * smoothstep((s - m.z_lo) / (m.z_hi - m.z_lo));
	double q2 = k * k / (R * R);
	double q6 = q2 * q2 * q2;
	return 4 * eps * q6 * (q6 - 1);
}

// The vertex (R, W) of the parabola through grid points i-1, i, i+1.
std::pair<double, double> parabola_vertex(const std::vector<double>& R,
                                          const std::vector<double>& W, int i) {
	double y0 = W[i - 1], y1 = W[i], y2 = W[i + 1], h = R[i + 1] - R[i];
	double den = y0 - 2 * y1 + y2;
	if (std::abs(den) < 1e-300) return {R[i], y1};
	double t = std::clamp(0.5 * (y0 - y2) / den, -1.0, 1.0);
	return {R[i] + t * h, y1 - 0.25 * (y0 - y2) * t};
}

Observables evaluate(const ToyModel& m, const SparseCounts& counts, double samples) {
	int n = kRadialPoints + 1;  // grid point 0 is R = 0, where g0 = 0
	std::vector<double> R(n), g(n, 0.0), W(n, 1e6);
	for (int i = 1; i < n; i++) {
		R[i] = i * kRStep;
		double sum = 0;
		for (const auto& [bin, count] : counts[i]) {
			double u = pair_energy(m, R[i], (bin + 0.5) * kBinSize) / kTemperature;
			if (u < 700) sum += count * std::exp(-u);
		}
		g[i] = sum / samples;
		if (g[i] > 0) W[i] = -kTemperature * std::log(g[i]);
	}

	const double r_max = std::pow(2.0, 1.0 / 6.0);
	int i_end = 0;
	while (i_end < n - 1 && R[i_end + 1] < r_max) i_end++;
	int ib = 1;
	for (int i = 1; i <= i_end; i++)
		if (W[i] < W[ib]) ib = i;
	int ih = ib;
	for (int i = ib; i <= i_end; i++)
		if (W[i] > W[ih]) ih = i;
	bool has_barrier = ih > ib && ih < i_end;
	auto [r_b, w_b] = parabola_vertex(R, W, ib);
	auto [r_h, w_h] = has_barrier ? parabola_vertex(R, W, ih) : std::make_pair(R[ih], W[ih]);

	double K = 0;
	for (int i = 0; i < n - 1 && R[i] < r_h; i++) {
		double r1 = std::min(R[i + 1], r_h);
		double f0 = R[i] * R[i] * g[i];
		double f1_full = R[i + 1] * R[i + 1] * g[i + 1];
		double f1 = f0 + (f1_full - f0) * (r1 - R[i]) / (R[i + 1] - R[i]);
		K += 0.5 * (f0 + f1) * (r1 - R[i]);
	}
	return {r_b, -w_b, r_h, w_h + 1, 2 * M_PI * K, has_barrier};
}

std::vector<ToyModel> read_models(const std::string& path) {
	std::ifstream in(path);
	if (!in) {
		std::cerr << "Cannot read " << path << "\n";
		std::exit(1);
	}
	std::vector<ToyModel> models;
	std::string line;
	std::getline(in, line);  // header
	while (std::getline(in, line)) {
		std::istringstream row(line);
		ToyModel m;
		row >> m.switching >> m.D_target >> m.B_target >> m.k0 >> m.delta >> m.s_lo >>
		    m.s_hi >> m.z_lo >> m.z_hi >> m.D >> m.B >> m.R_h >> m.K_n >> m.source;
		if (row) models.push_back(m);
	}
	return models;
}

double median(std::vector<double> v) {
	std::sort(v.begin(), v.end());
	return v.empty() ? 0 : v[v.size() / 2];
}

int main(int argc, char** argv) {
	std::string models_path = argc > 1 ? argv[1] : "toy_models.tsv";
	long long samples = argc > 2 ? std::atoll(argv[2]) : 100000000;
	std::string out_path = argc > 3 ? argv[3] : "toy_histogram.tsv";
	if (samples <= 0) {
		std::cerr << "The number of samples must be positive\n";
		return 1;
	}

	std::vector<ToyModel> models = read_models(models_path);
	HistogramSpec spec{kAnchor, kRadialPoints, kRStep, kMaxBin, kBinSize, samples};
	SparseCounts counts = load_or_sample(spec);

	std::vector<Observables> results(models.size());
	#pragma omp parallel for schedule(dynamic, 16)
	for (std::size_t k = 0; k < models.size(); k++)
		results[k] = evaluate(models[k], counts, double(samples));

	std::ofstream out(out_path);
	out << std::setprecision(10);
	out << "switching\tD_target\tB_target\tsource\tD_quadrature\tD_histogram\tB_quadrature\t"
	       "B_histogram\tR_h_quadrature\tR_h_histogram\tK_n_quadrature\tK_n_histogram\t"
	       "has_barrier\n";
	std::vector<double> dD, dB, dRh, rel_K;
	for (std::size_t k = 0; k < models.size(); k++) {
		const ToyModel& m = models[k];
		const Observables& o = results[k];
		out << m.switching << '\t' << m.D_target << '\t' << m.B_target << '\t' << m.source << '\t'
		    << m.D << '\t' << o.D << '\t' << m.B << '\t' << o.B << '\t' << m.R_h << '\t' << o.R_h
		    << '\t' << m.K_n << '\t' << o.K_n << '\t' << o.has_barrier << '\n';
		dD.push_back(std::abs(o.D - m.D));
		dB.push_back(std::abs(o.B - m.B));
		dRh.push_back(std::abs(o.R_h - m.R_h));
		rel_K.push_back(std::abs(o.K_n / m.K_n - 1));
	}

	auto report = [](const char* name, const std::vector<double>& v) {
		std::cout << std::setw(22) << std::left << name << " median " << std::setw(12)
		          << median(v) << " max " << *std::max_element(v.begin(), v.end()) << "\n";
	};
	std::cout << models.size() << " toy models, histogram vs quadrature:\n";
	report("|dD| (epsilon)", dD);
	report("|dB| (epsilon)", dB);
	report("|dR_h| (sigma)", dRh);
	report("|K_n ratio - 1|", rel_K);
	std::cout << "Per-model table: " << out_path << "\n";
}
