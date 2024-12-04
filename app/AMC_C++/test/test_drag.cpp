#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/io.hpp>

namespace ublas = boost::numeric::ublas;


double get_Bstar_from_TLE(const std::string& fname) {
    std::ifstream file(fname);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open file " << fname << std::endl;
        return -1; 
    }

    std::string tline;
    std::getline(file, tline);
    file.close();

    if (tline.length() < 61) {
        std::cerr << "Error: TLE line too short" << std::endl;
        return -1; 
    }

    // Extract BStar components
    int BStar_sign = (tline[53] == '-') ? -1 : 1; 
    double BStar_term = std::stod("0." + tline.substr(54, 5));
    int BStar_exp_sign = (tline[59] == '-') ? -1 : 1;
    int BStar_exp = tline[60] - '0'; // Convert char to integer

    // Calculate BStar
    double BStar = BStar_sign * BStar_term * std::pow(10, BStar_exp_sign * BStar_exp);

    return BStar;
}

double USSA76_atmosphere(double z) {
    // Geometric altitudes (km) 
    ublas::vector<double> h(28);
    h(0) = 0;   h(1) = 25;  h(2) = 30;  h(3) = 40;  h(4) = 50;  h(5) = 60;  h(6) = 70;
    h(7) = 80;  h(8) = 90;  h(9) = 100; h(10) = 110; h(11) = 120; h(12) = 130; h(13) = 140;
    h(14) = 150; h(15) = 180; h(16) = 200; h(17) = 250; h(18) = 300; h(19) = 350; h(20) = 400;
    h(21) = 450; h(22) = 500; h(23) = 600; h(24) = 700; h(25) = 800; h(26) = 900; h(27) = 1000;

    // Corresponding densities (kg/m^3) from USSA76
    ublas::vector<double> r(28);
    r(0) = 1.225;        r(1) = 4.008e-2;  r(2) = 1.841e-2;  r(3) = 3.996e-3;  r(4) = 1.027e-3;  r(5) = 3.097e-4;  r(6) = 8.283e-5;
    r(7) = 1.846e-5;    r(8) = 3.416e-6;  r(9) = 5.606e-7;  r(10) = 9.708e-8; r(11) = 2.222e-8; r(12) = 8.152e-9; r(13) = 3.831e-9;
    r(14) = 2.076e-9;   r(15) = 5.194e-10; r(16) = 2.541e-10; r(17) = 6.073e-11; r(18) = 1.916e-11; r(19) = 7.014e-12; r(20) = 2.803e-12;
    r(21) = 1.184e-12;  r(22) = 5.215e-13; r(23) = 1.137e-13; r(24) = 3.070e-14; r(25) = 1.136e-14; r(26) = 5.759e-15; r(27) = 3.561e-15;

    // Scale heights (km)
    ublas::vector<double> H(28);
    H(0) = 7.310;  H(1) = 6.427;  H(2) = 6.546;  H(3) = 7.360;  H(4) = 8.342;  H(5) = 7.583;  H(6) = 6.661;
    H(7) = 5.927;  H(8) = 5.533;  H(9) = 5.703;  H(10) = 6.782; H(11) = 9.973; H(12) = 13.243; H(13) = 16.322;
    H(14) = 21.652; H(15) = 27.974; H(16) = 34.934; H(17) = 43.342; H(18) = 49.755; H(19) = 54.513; H(20) = 58.019;
    H(21) = 60.980; H(22) = 65.654; H(23) = 76.377; H(24) = 100.587; H(25) = 147.203; H(26) = 208.020; H(27) = 250.0; 

    // Handle altitudes outside of the range
    if (z > 1000) z = 1000;
    else if (z < 0) z = 0;

    // Determine the interpolation interval
    int i;
    for (i = 0; i < 27; ++i) {
        if (z >= h(i) && z < h(i + 1)) break;
    }
    if (z == 1000) i = 27;

    // Exponential interpolation
    double density = r(i) * std::exp(-(z - h(i)) / H(i));

    return density;
}

ublas::vector<double> cross_product(const ublas::vector<double>& a, const ublas::vector<double>& b) {
    assert(a.size() == 3 && b.size() == 3);
    ublas::vector<double> result(3);
    result(0) = a(1) * b(2) - a(2) * b(1);
    result(1) = a(2) * b(0) - a(0) * b(2);
    result(2) = a(0) * b(1) - a(1) * b(0);
    return result;
}

ublas::vector<double> drag_perturbations(
    const ublas::vector<double> &r_ecef, 
    const ublas::vector<double> &v_ecef,
    double BStar
) {
    const double Re = 6378.14; // Earth's radius in km
    const double mu = 398600; // Standard gravitational parameter of Earth in km^3/s^2
    ublas::vector<double> wE(3, 0.0); // Angular velocity of Earth in rad/s
    wE(2) = 7.2921159e-5; // Only z-component is non-zero
    const double rho_0 = 0.15696615; // kg/(m^2 * Re)

    // Calculate relative velocity
    ublas::vector<double> Vrel = v_ecef - cross_product(wE, r_ecef);
    double vrel = ublas::norm_2(Vrel);
    ublas::vector<double> uv = Vrel / vrel;

    // Calculate altitude and atmospheric density
    double r_bar = ublas::norm_2(r_ecef);
    double alt = r_bar - Re;
    double rho_h_alt = USSA76_atmosphere(alt);

    // Drag
    ublas::vector<double> aD = -(rho_h_alt / rho_0) * BStar * pow(1000 * vrel, 2) * uv;
    aD /= 1000; // Convert to m/s^2

    return aD;
}


int main() {
    const std::string tle_filename = "input_tle.txt";
    double BC = get_Bstar_from_TLE(tle_filename);

    std::cout << "BStar:" << BC << std::endl;

    // Define r_ecef and v_ecef as 3x1 vectors of numeric values
    ublas::vector<double> r_ecef(3); // Position in ECEF (km)
    r_ecef(0) = 6771.0;   // X-component 
    r_ecef(1) = 0.0;         // Y-component
    r_ecef(2) = 0.0;   // Z-component 

    ublas::vector<double> v_ecef(3); // Velocity in ECEF (km/s)
    v_ecef(0) = 0.0;       // X-component
    v_ecef(1) = 7.6;       // Y-component
    v_ecef(2) = 0.0;        // Z-component

    ublas::vector<double> acc_drag = drag_perturbations(r_ecef, v_ecef, BC);

    std::cout << "Perturbing Accelerations (m/s^2): ";
    for (unsigned i = 0; i < acc_drag.size(); ++i) {
        std::cout << acc_drag(i); // 
        if (i < acc_drag.size() - 1) std::cout << ", "; 
    }
    std::cout << "\n";

    return 0;
}
