// Tabulated equation of state at mu_B = 0 (EOS_to_use 24): one table per
// sample of a Gaussian-process EoS ensemble, read from
//   $HYDROPROGRAMPATH/EOS/EOS-gp/Tsw_<T_sw>/<gp_type>/[<EOS_gp_mean>/]
//       l<EOS_gp_l>_s<EOS_gp_sigma>/eos_<EOS_gp_type>_<EOS_gp_sample>_l<l>_s<sigma>.dat
// or, if EOS_table_file is given, from that file (path as given).
// File: first line the number of rows N (the rest of the line is ignored),
// then N rows of
//   e [GeV/fm^3]  T [GeV]  P [GeV/fm^3]  cs^2  s [1/fm^3]
// on a non-uniform grid in e, increasing.  Linear interpolation inside the
// table; above it an exponential approach to fixed asymptotic values.
// Rows are found in O(1) through an index over the bit pattern of e (which
// increases with e for e > 0, roughly like log2 e; built when the table is
// read), and P, dP/de and cs^2 come from one row search, with
// dP/de the slope of the bracketing segment (as interpolate1D_with_gradients
// does for the uniform tables of the other EoS).
// Ported from luizafperin/MUSIC (branch main, ad67922, Luiza Perin).

#ifndef SRC_EOS_GP_H_
#define SRC_EOS_GP_H_

#include <cstdint>
#include <string>
#include <vector>

#include "eos_base.h"

class EOS_gp : public EOS_base {
 private:
    const int eos_id;
    int l;
    int sigma;
    int T_sw;
    std::string eos_type;
    std::string sample;
    std::string gp_type;
    std::string mean;
    std::string table_file;  // explicit table; empty: the EOS-gp/ layout

    // tables of this EoS only (pressure_tb and temperature_tb are in
    // EOS_base)
    EosTable cs2_tb;
    EosTable entropy_tb;
    EosTable energy_tb;

    // O(1) row search: the row bracketing e starts at
    // row_of_bin_[(bits(e) - bits_lo_) >> bin_shift_]
    std::vector<int> row_of_bin_;
    int first_positive_row_ = 0;
    uint64_t bits_lo_ = 0;
    int bin_shift_ = 0;
    void build_row_index();
    //! i with e_i <= e < e_{i+1}, for e_0 <= e < e_{N-1}
    int find_row(double e) const;
    //! table value at e inside the table (e_0 <= e <= e_{N-1}), linear in e
    double table_value(double e, const EosTable &table) const;
    //! table value at e (1/fm^4), as interpolate1D_nonuniform
    double lookup(
        double e, const EosTable &table, double asymptotic_value) const;
    //! y(e) from the tables x[i], y[i] on a non-uniform, increasing grid in
    //! e; above the table an exponential approach to asymptotic_value
    double interpolate1D_nonuniform(
        double e, const EosTable &table_x, const EosTable &table_y,
        double asymptotic_value) const;

 public:
    EOS_gp(const int eos_id_in, int l_in, int sigma_in, int T_sw_in,
           const std::string &eos_type_in, const std::string &sample_in,
           const std::string &gp_type_in, const std::string &mean_in);
    ~EOS_gp() = default;

    void set_table_file(const std::string &file) { table_file = file; }
    std::string table_path() const;

    void initialize_eos();
    double p_e_func(double e, double rhob, double rhoq = 0.0,
                    double rhos = 0.0) const;
    double get_temperature(double e, double rhob, double rhoq = 0.0,
                           double rhos = 0.0) const;
    double get_pressure(double e, double rhob, double rhoq = 0.0,
                        double rhos = 0.0) const;
    double get_cs2(double e, double rhob, double rhoq = 0.0,
                   double rhos = 0.0) const;
    double get_s2e(double s, double rhob, double rhoq = 0.0,
                   double rhos = 0.0) const;
    double get_T2e(double T, double rhob, double rhoq = 0.0,
                   double rhos = 0.0) const;

    void get_pressure_with_gradients(
        double epsilon, double rhob, double rhoq, double rhos, double &p,
        double &dpde, double &dpdrhob, double &dpdrhoq,
        double &dpdrhos) const;
    void get_pressure_with_gradients_and_cs2(
        double epsilon, double rhob, double rhoq, double rhos, double &p,
        double &dpde, double &dpdrhob, double &dpdrhoq, double &dpdrhos,
        double &cs2) const;

    void check_eos() const { check_eos_no_muB(); }

    //! The tables on nodes evenly spaced in ln e, for the device EoS (type
    //! 4): e_i (1/fm^4) from the first e > 0 of the table to its last, with
    //! P_i, T_i (1/fm^4, 1/fm) and c_s^2_i as get_pressure, get_temperature
    //! and get_cs2 give them there; v0 holds P, T, c_s^2 at e = 0 (below
    //! e_0 the host interpolates linearly from them). Between two nodes the
    //! device interpolates linearly in e, as the host does between rows, so
    //! the two differ only where a row of the table falls between nodes.
    void resampled_tables(
        double dLnE, std::vector<double> &e, std::vector<double> &p,
        std::vector<double> &T, std::vector<double> &cs2,
        double v0[3]) const;
};

#endif  // SRC_EOS_GP_H_
