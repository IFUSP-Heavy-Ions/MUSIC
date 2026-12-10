// Tabulated equation of state at mu_B = 0 (EOS_to_use 24), see eos_gp.h.
// Ported from luizafperin/MUSIC (branch main, ad67922, Luiza Perin).

#include "eos_gp.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

#include "util.h"

using std::string;

EOS_gp::EOS_gp(const int eos_id_in, int l_in, int sigma_in, int T_sw_in,
               const std::string &eos_type_in, const std::string &sample_in,
               const std::string &gp_type_in, const std::string &mean_in)
    : eos_id(eos_id_in), l(l_in), sigma(sigma_in), T_sw(T_sw_in),
      eos_type(eos_type_in), sample(sample_in), gp_type(gp_type_in),
      mean(mean_in) {
    set_EOS_id(eos_id);
    set_number_of_tables(0);
    set_eps_max(1e5);
    set_flag_muB(false);
    set_flag_muS(false);
    set_flag_muQ(false);
}

std::string EOS_gp::table_path() const {
    if (!table_file.empty()) return table_file;
    std::ostringstream path;
    path << get_hydro_env_path() << "/EOS/EOS-gp/Tsw_" << T_sw << "/"
         << gp_type << "/";
    if (gp_type == "unconstrained") {
        path << mean << "/";
    }
    path << "l" << l << "_s" << sigma << "/eos_" << eos_type << "_" << sample
         << "_l" << l << "_s" << sigma << ".dat";
    return path.str();
}

void EOS_gp::initialize_eos() {
    const std::string eos_file_name = table_path();
    music_message << "reading EOS_gp from " << eos_file_name;
    music_message.flush("info");

    std::ifstream eos_file(eos_file_name);
    if (!eos_file.is_open()) {
        music_message << "Could not open EOS file: " << eos_file_name;
        music_message.flush("error");
        exit(1);
    }

    set_number_of_tables(1);
    resize_table_info_arrays();
    const int ntables = get_number_of_tables();
    pressure_tb.resize(ntables);
    temperature_tb.resize(ntables);
    cs2_tb.resize(ntables);
    entropy_tb.resize(ntables);
    energy_tb.resize(ntables);

    for (int itable = 0; itable < ntables; itable++) {
        nb_length[itable] = 1;  // mu_B = 0: one row in rho_B
        eos_file >> e_length[itable];
        string dummy;
        std::getline(eos_file, dummy);  // rest of the first line
        for (EosTable *tb : {&pressure_tb, &temperature_tb, &cs2_tb,
                             &entropy_tb, &energy_tb}) {
            tb->allocate(itable, nb_length[itable], e_length[itable]);
        }
        string line;
        for (int ii = 0; ii < e_length[itable]; ii++) {
            std::getline(eos_file, line);
            std::istringstream iss(line);
            double energy, temperature, pressure, cs2, entropy;
            if (!(iss >> energy >> temperature >> pressure >> cs2
                  >> entropy)) {
                music_message << "EOS_gp: cannot parse line " << ii + 2
                              << " of " << eos_file_name << ": " << line;
                music_message.flush("error");
                exit(1);
            }
            energy_tb[itable][0][ii] = energy / Util::hbarc;  // 1/fm^4
            temperature_tb[itable][0][ii] = temperature / Util::hbarc;  // 1/fm
            pressure_tb[itable][0][ii] = pressure / Util::hbarc;  // 1/fm^4
            cs2_tb[itable][0][ii] = cs2;
            entropy_tb[itable][0][ii] = entropy;  // 1/fm^3
        }
        music_message << "EOS_gp: " << e_length[itable]
                      << " rows, e up to "
                      << energy_tb[itable][0][e_length[itable] - 1]
                             * Util::hbarc
                      << " GeV/fm^3";
        music_message.flush("info");
    }
    build_row_index();
}

namespace {
//! the bit pattern of a double; for e > 0 it increases with e
inline uint64_t bits_of(double e) {
    uint64_t b;
    std::memcpy(&b, &e, sizeof b);
    return b;
}
inline double double_of(uint64_t b) {
    double e;
    std::memcpy(&e, &b, sizeof e);
    return e;
}
}  // namespace

void EOS_gp::build_row_index() {
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    first_positive_row_ = 0;
    while (first_positive_row_ < N - 1 && xe[first_positive_row_] <= 0.0) {
        first_positive_row_++;
    }
    bits_lo_ = bits_of(xe[first_positive_row_]);
    const uint64_t span = bits_of(xe[N - 1]) - bits_lo_;
    // about four bins per row (at most 2^22 bins)
    const uint64_t target = std::max<uint64_t>(
        1, std::min<uint64_t>(4ULL*(N - first_positive_row_), 1ULL << 22));
    bin_shift_ = 0;
    while ((span >> bin_shift_) > target) bin_shift_++;
    const uint64_t n_bins = (span >> bin_shift_) + 1;
    row_of_bin_.assign(n_bins, first_positive_row_);
    int i = first_positive_row_;
    for (uint64_t k = 0; k < n_bins; k++) {
        // the last row at or below the lower edge of bin k
        const double edge = double_of(bits_lo_ + (k << bin_shift_));
        while (i + 1 < N - 1 && xe[i + 1] <= edge) i++;
        row_of_bin_[k] = i;
    }
}

int EOS_gp::find_row(double e) const {
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    int i;
    if (e < xe[first_positive_row_]) {
        i = std::max(0, first_positive_row_ - 1);
        while (i > 0 && xe[i] > e) i--;
    } else {
        uint64_t k = (bits_of(e) - bits_lo_) >> bin_shift_;
        if (k >= row_of_bin_.size()) k = row_of_bin_.size() - 1;
        i = row_of_bin_[k];
    }
    while (i < N - 2 && xe[i + 1] <= e) i++;
    return i;
}

double EOS_gp::lookup(double e, const EosTable &table,
                      double asymptotic_value) const {
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    if (e < xe[0] || e >= xe[N - 1]) {
        // below (error) or above (extrapolation) the table
        return interpolate1D_nonuniform(e, energy_tb, table,
                                        asymptotic_value);
    }
    const double *ye = table[0][0];
    const int i = find_row(e);
    const double frac = (e - xe[i])/(xe[i + 1] - xe[i]);
    return ye[i]*(1.0 - frac) + ye[i + 1]*frac;
}

double EOS_gp::interpolate1D_nonuniform(
    double e, const EosTable &table_x, const EosTable &table_y,
    double asymptotic_value) const {
    // from luizafperin/MUSIC (main, ad67922)
    const int N_e = e_length[0];
    const double *xe = table_x[0][0];
    const double *ye = table_y[0][0];

    if (e < xe[0]) {
        std::cerr << "Energy point out of table limits (below)" << std::endl;
        exit(1);
    }

    // extrapolation above the table
    if (e >= xe[N_e - 1]) {
        const double x0 = xe[N_e - 1];
        const double y0 = ye[N_e - 1];
        const double x1 = xe[N_e - 2];
        const double y1 = ye[N_e - 2];
        const double slope = (y0 - y1)/(x0 - x1);
        const double delta = asymptotic_value - y0;
        if (std::abs(delta) < 1e-12 || std::abs(slope) < 1e-12) {
            return asymptotic_value;
        }
        if (delta*slope <= 0) {
            std::cerr << "Slope not pointing toward asymptote" << std::endl;
            exit(1);
        }
        const double k = slope/delta;
        return asymptotic_value - delta*std::exp(-k*(e - x0));
    }

    // linear interpolation inside the table
    int i = static_cast<int>(std::upper_bound(xe, xe + N_e, e) - xe) - 1;
    if (i < 0) i = 0;
    if (i > N_e - 2) i = N_e - 2;
    const double frac = (e - xe[i])/(xe[i + 1] - xe[i]);
    return ye[i]*(1.0 - frac) + ye[i + 1]*frac;
}

double EOS_gp::table_value(double e, const EosTable &table) const {
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    const double *ye = table[0][0];
    if (e >= xe[N - 1]) return ye[N - 1];
    const int i = find_row(e);
    const double frac = (e - xe[i]) / (xe[i + 1] - xe[i]);
    return ye[i] * (1.0 - frac) + ye[i + 1] * frac;
}

void EOS_gp::resampled_tables(
    double dLnE, std::vector<double> &e, std::vector<double> &p,
    std::vector<double> &T, std::vector<double> &cs2, double v0[3]) const {
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    const double e0 = xe[first_positive_row_];
    const double eTop = xe[N - 1];
    const double lnSpan = std::log(eTop / e0);
    const int n = std::max(2, static_cast<int>(std::ceil(lnSpan / dLnE)) + 1);
    const double dLn = lnSpan / (n - 1);
    e.resize(n);
    p.resize(n);
    T.resize(n);
    cs2.resize(n);
    for (int i = 0; i < n; i++) {
        double ei = e0 * std::exp(i * dLn);
        if (i == 0) ei = e0;
        if (i == n - 1) ei = eTop;
        e[i] = ei;
        // as get_pressure, get_temperature and get_cs2 inside the table
        p[i] = std::max(Util::small_eps, table_value(ei, pressure_tb));
        T[i] = std::max(Util::small_eps, table_value(ei, temperature_tb));
        cs2[i] = std::max(Util::small_eps, table_value(ei, cs2_tb));
    }
    // below e_0: linear from the e = 0 row (0 if the table has none)
    const bool zeroRow = (first_positive_row_ > 0 && xe[0] == 0.0);
    v0[0] = zeroRow ? pressure_tb[0][0][0] : 0.0;
    v0[1] = zeroRow ? temperature_tb[0][0][0] : 0.0;
    v0[2] = zeroRow ? cs2_tb[0][0][0] : 0.0;
}

//! dP/de: the slope of the table segment holding e (outside the table, a
//! finite difference of the extrapolated pressure)
double EOS_gp::p_e_func(double e, double rhob, double rhoq,
                        double rhos) const {
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    if (e < xe[0] || e >= xe[N - 1]) return get_dpOverde3(e, rhob);
    const double *P = pressure_tb[0][0];
    const int i = find_row(e);
    return (P[i + 1] - P[i])/(xe[i + 1] - xe[i]);
}

void EOS_gp::get_pressure_with_gradients(
    double epsilon, double rhob, double rhoq, double rhos, double &p,
    double &dpde, double &dpdrhob, double &dpdrhoq, double &dpdrhos) const {
    double cs2;
    get_pressure_with_gradients_and_cs2(epsilon, rhob, rhoq, rhos, p, dpde,
                                        dpdrhob, dpdrhoq, dpdrhos, cs2);
}

void EOS_gp::get_pressure_with_gradients_and_cs2(
    double epsilon, double rhob, double rhoq, double rhos, double &p,
    double &dpde, double &dpdrhob, double &dpdrhoq, double &dpdrhos,
    double &cs2) const {
    // one row search for P, dP/de and the tabulated cs^2
    dpdrhob = 0.0;  // mu_B = 0 EoS
    dpdrhoq = 0.0;
    dpdrhos = 0.0;
    const int N = e_length[0];
    const double *xe = energy_tb[0][0];
    if (epsilon < xe[0] || epsilon >= xe[N - 1]) {
        p = get_pressure(epsilon, rhob);
        dpde = get_dpOverde3(epsilon, rhob);
        cs2 = get_cs2(epsilon, rhob);
        return;
    }
    const double *P = pressure_tb[0][0];
    const double *C = cs2_tb[0][0];
    const int i = find_row(epsilon);
    const double frac = (epsilon - xe[i])/(xe[i + 1] - xe[i]);
    p = std::max(Util::small_eps, P[i]*(1.0 - frac) + P[i + 1]*frac);
    dpde = (P[i + 1] - P[i])/(xe[i + 1] - xe[i]);
    cs2 = std::max(Util::small_eps, C[i]*(1.0 - frac) + C[i + 1]*frac);
}

//! local temperature [1/fm] from e [1/fm^4]
double EOS_gp::get_temperature(double e, double rhob, double rhoq,
                               double rhos) const {
    double T = lookup(e, temperature_tb, 7000.);
    return std::max(Util::small_eps, T);
}

//! local pressure [1/fm^4] from e [1/fm^4]
double EOS_gp::get_pressure(double e, double rhob, double rhoq,
                            double rhos) const {
    double f = lookup(e, pressure_tb, 200. / Util::hbarc);
    return std::max(Util::small_eps, f);
}

double EOS_gp::get_cs2(double e, double rhob, double rhoq,
                       double rhos) const {
    double f = lookup(e, cs2_tb, 0.333);
    return std::max(Util::small_eps, f);
}

double EOS_gp::get_s2e(double s, double rhob, double rhoq,
                       double rhos) const {
    return get_s2e_finite_rhob(s, 0.0);
}

double EOS_gp::get_T2e(double T_in_GeV, double rhob, double rhoq,
                       double rhos) const {
    return get_T2e_finite_rhob(T_in_GeV, 0.0);
}
