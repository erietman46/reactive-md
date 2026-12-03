// The Monte Carlo histogram of the patch-patch distance s at fixed centre
// distance R, for two patches at `anchor` from their centres with uniformly
// random orientations. It depends only on the geometry (anchor, the R grid
// and the s bins), not on the potential, so it is sampled once per anchor,
// saved, and reused by every fit and every model with that anchor.
//
// All lengths are in units of sigma. Radial point i (1..nr) is at
// R = i * r_step; index 0 is unused, as in fit_radial.cpp.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <utility>
#include <vector>

struct HistogramSpec {
	double anchor;         // patch distance from the centre
	int nr;                // number of radial points
	double r_step;         // spacing of the radial points
	int max_bin;           // number of s bins
	double bin_size;       // width of an s bin
	long long samples;     // random patch pairs per radial point
};

// counts[i]: the non-empty bins of radial point i as (bin, count) pairs.
using SparseCounts = std::vector<std::vector<std::pair<int, int>>>;

struct Vec3 {
	double Bx, By, Bz;
};

// Random point on the unit sphere (Marsaglia).
inline Vec3 random_unit_vector(std::mt19937& rng) {
	std::uniform_real_distribution<double> uniform(-1.0, 1.0);
	double a, b, q;
	do {
		a = uniform(rng);
		b = uniform(rng);
		q = a * a + b * b;
	} while (q >= 1);
	double ranh = 2.0 * std::sqrt(1 - q);
	return Vec3{a * ranh, b * ranh, 1.0 - 2.0 * q};
}

// The radial points are independent, so they are shared out over threads.
// Each one has its own generator seeded from (42, i), so the counts do not
// depend on the number of threads.
inline SparseCounts sample_patch_histogram(const HistogramSpec& spec) {
	SparseCounts counts(spec.nr + 1);
	const double inv_bin = 1.0 / spec.bin_size;
	#pragma omp parallel for schedule(dynamic, 1)
	for (int i = 1; i <= spec.nr; i++) {
		std::seed_seq seed{42, i};
		std::mt19937 rng(seed);
		std::vector<int> dense(spec.max_bin, 0);
		double r = i * spec.r_step;
		for (long long j = 0; j < spec.samples; j++) {
			// patch 1 at anchor*n1, patch 2 at (r,0,0) + anchor*n2
			Vec3 n1 = random_unit_vector(rng);
			Vec3 n2 = random_unit_vector(rng);
			double dx = spec.anchor * n1.Bx - (spec.anchor * n2.Bx + r);
			double dy = spec.anchor * n1.By - spec.anchor * n2.By;
			double dz = spec.anchor * n1.Bz - spec.anchor * n2.Bz;
			double s = std::sqrt(dx * dx + dy * dy + dz * dz);
			int bin = static_cast<int>(s * inv_bin);
			if (bin < spec.max_bin) dense[bin]++;
		}
		for (int b = 0; b < spec.max_bin; b++)
			if (dense[b] > 0) counts[i].emplace_back(b, dense[b]);
	}
	return counts;
}

// The default file name, which records the geometry and the sample count.
inline std::string histogram_path(const HistogramSpec& spec) {
	char name[160];
	std::snprintf(name, sizeof name, "histogram_a%.6g_dr%.6g_nr%d_ds%.6g_n%lld.bin",
	              spec.anchor, spec.r_step, spec.nr, spec.bin_size, spec.samples);
	return name;
}

template <typename T>
void write_value(std::ofstream& out, const T& value) {
	out.write(reinterpret_cast<const char*>(&value), sizeof value);
}

template <typename T>
void read_value(std::ifstream& in, T& value) {
	in.read(reinterpret_cast<char*>(&value), sizeof value);
}

// Binary layout: the spec field by field, then per radial point the number
// of non-empty bins followed by their (bin, count) pairs.
inline bool save_histogram(const HistogramSpec& spec, const SparseCounts& counts,
                           const std::string& path) {
	std::ofstream out(path, std::ios::binary);
	if (!out) return false;
	write_value(out, spec.anchor);
	write_value(out, spec.nr);
	write_value(out, spec.r_step);
	write_value(out, spec.max_bin);
	write_value(out, spec.bin_size);
	write_value(out, spec.samples);
	for (int i = 1; i <= spec.nr; i++) {
		std::int64_t n = static_cast<std::int64_t>(counts[i].size());
		write_value(out, n);
		out.write(reinterpret_cast<const char*>(counts[i].data()),
		          static_cast<std::streamsize>(n * sizeof(std::pair<int, int>)));
	}
	return static_cast<bool>(out);
}

// Loads `path` into `counts` if it holds a histogram of exactly `spec`.
inline bool load_histogram(const HistogramSpec& spec, const std::string& path,
                           SparseCounts& counts) {
	std::ifstream in(path, std::ios::binary);
	if (!in) return false;
	HistogramSpec stored{};
	read_value(in, stored.anchor);
	read_value(in, stored.nr);
	read_value(in, stored.r_step);
	read_value(in, stored.max_bin);
	read_value(in, stored.bin_size);
	read_value(in, stored.samples);
	bool same = in && stored.anchor == spec.anchor && stored.nr == spec.nr &&
	            stored.r_step == spec.r_step && stored.max_bin == spec.max_bin &&
	            stored.bin_size == spec.bin_size && stored.samples == spec.samples;
	if (!same) {
		std::cerr << path << " holds a histogram of another geometry or sample count; ignoring it\n";
		return false;
	}
	counts.assign(spec.nr + 1, {});
	for (int i = 1; i <= spec.nr; i++) {
		std::int64_t n = 0;
		read_value(in, n);
		counts[i].resize(static_cast<std::size_t>(n));
		in.read(reinterpret_cast<char*>(counts[i].data()),
		        static_cast<std::streamsize>(n * sizeof(std::pair<int, int>)));
	}
	return static_cast<bool>(in);
}

// The saved histogram of `spec` if there is one, otherwise a fresh sample
// that is saved for the next run.
inline SparseCounts load_or_sample(const HistogramSpec& spec) {
	const std::string path = histogram_path(spec);
	SparseCounts counts;
	if (load_histogram(spec, path, counts)) {
		std::cout << "Loaded the patch-distance histogram from " << path << std::endl;
		return counts;
	}
	std::cout << "Sampling " << spec.samples << " pairs at each of " << spec.nr
	          << " radial points (anchor " << spec.anchor << ")..." << std::endl;
	counts = sample_patch_histogram(spec);
	if (save_histogram(spec, counts, path))
		std::cout << "Saved the histogram to " << path << std::endl;
	else
		std::cerr << "Could not save the histogram to " << path << std::endl;
	return counts;
}
