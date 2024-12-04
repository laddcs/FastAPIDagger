#include <iostream>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <cmath>
#include <tbb/tbb.h>
#include <fstream>
#include <string>
#include <cmath>

#include "Astro_Functions.h"
#include "Perturbations.h"

#include "MatrixOperations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include "SGP4.h"


// iau80data iau80arr;
// eOpt opt;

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

// Function to compute atmospheric dragS
// ublas::vector<double> atmospheric_drag(const ublas::vector<double> &r_ecef, const ublas::vector<double> &v_ecef, double B, double rho) {
//     ublas::vector<double> v_vec = v_ecef;
//     double v = norm_2(v_vec);
//     return -(0.5) * rho * B * v * v_vec;
// }


// Function to compute gravitational perturbations
ublas::vector<double> gravitational_perturbations(double mu, double r_bar, const ublas::vector<double> &r) {
    ublas::vector<double> aJ_sum(3);
    aJ_sum.clear();
    double Re = 6378.14;
    double J2 = 0.001082;  // J2 value
    double J3 = -2.33936e-3 * J2;  // J3 value
    double J4 = -1.49601e-3 * J2;  // J4 value
    double J5 = -0.20995e-3 * J2;  // J5 value
    double J6 = 0.49941e-3 * J2;  // J6 value

    // J2 perturbation acceleration
    ublas::vector<double> aJ2(3);
    double aJ2_factor = -1.5 * J2 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 2);
    double aJ2_common = (1 - 5 * std::pow(r(2), 2) / std::pow(r_bar, 2));
    aJ2(0) = aJ2_factor * aJ2_common * r(0) / r_bar;
    aJ2(1) = aJ2_factor * aJ2_common * r(1) / r_bar;
    aJ2(2) = aJ2_factor * (3 - 5 * std::pow(r(2), 2) / std::pow(r_bar, 2)) * r(2) / r_bar;

    // std::cout << "aJ2(0) = " << aJ2(0) << std::endl;
    // std::cout << "aJ2(1) = " << aJ2(1) << std::endl;
    // std::cout << "aJ2(2) = " << aJ2(2) << std::endl;

    // aJ2(0) = 0;
    // aJ2(1) = 0;
    // aJ2(2) = 0;

    // J3 perturbation acceleration
    ublas::vector<double> aJ3(3);
    double aJ3_factor = 0.5 * J3 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 3);
    double aJ3_common = 5 * (7 * std::pow(r(2), 3) / std::pow(r_bar, 3) - 3 * r(2) / r_bar);
    aJ3(0) = aJ3_factor * aJ3_common * r(0) / r_bar;
    aJ3(1) = aJ3_factor * aJ3_common * r(1) / r_bar;
    aJ3(2) = aJ3_factor * 3 * (1 - 10 * std::pow(r(2), 2) / std::pow(r_bar, 2) + (35 * std::pow(r(2), 4)) / (3 * std::pow(r_bar, 4)));

    // J4 perturbation acceleration
    ublas::vector<double> aJ4(3);
    double aJ4_factor = (5.0 / 8.0) * J4 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 4);
    double aJ4_common = (3 - 42 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 63 * std::pow(r(2), 4) / std::pow(r_bar, 4));
    aJ4(0) = aJ4_factor * aJ4_common * r(0) / r_bar;
    aJ4(1) = aJ4_factor * aJ4_common * r(1) / r_bar;
    aJ4(2) = aJ4_factor * (15 - 70 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 63 * std::pow(r(2), 4) / std::pow(r_bar, 4)) * r(2) / r_bar;

    // J5 perturbation acceleration
    ublas::vector<double> aJ5(3);
    double aJ5_factor = (1.0 / 8.0) * J5 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 5);
    double aJ5_common = 3 * (35 * r(2) / r_bar - 210 * std::pow(r(2), 3) / std::pow(r_bar, 3) + 231 * std::pow(r(2), 5) / std::pow(r_bar, 5));
    aJ5(0) = aJ5_factor * aJ5_common * r(0) / r_bar;
    aJ5(1) = aJ5_factor * aJ5_common * r(1) / r_bar;
    aJ5(2) = aJ5_factor * (693 * std::pow(r(2), 6) / std::pow(r_bar, 6) - 945 * std::pow(r(2), 4) / std::pow(r_bar, 4) + 315 * std::pow(r(2), 2) / std::pow(r_bar, 2) - 15);

    // J6 perturbation acceleration
    ublas::vector<double> aJ6(3);
    double aJ6_factor = -(1.0 / 16.0) * J6 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 6);
    double aJ6_common = (35 - 945 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 3465 * std::pow(r(2), 4) / std::pow(r_bar, 4) - 3003 * std::pow(r(2), 6) / std::pow(r_bar, 6));
    aJ6(0) = aJ6_factor * aJ6_common * r(0) / r_bar;
    aJ6(1) = aJ6_factor * aJ6_common * r(1) / r_bar;
    aJ6(2) = aJ6_factor * (245 - 2205 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 4851 * std::pow(r(2), 4) / std::pow(r_bar, 4) - 3003 * std::pow(r(2), 6) / std::pow(r_bar, 6)) * r(2) / r_bar;

    // Summing up all perturbation accelerations
    aJ_sum = aJ2 + aJ3 + aJ4 + aJ5 + aJ6;
    // aJ_sum = aJ2;

    // std::cout << "aJ_sum: " << aJ_sum << "\n";

    return aJ_sum;
}


// Function to compute gravitational perturbations
// ublas::vector<double> gravitational_perturbations(double mu, double r_bar, const ublas::vector<double> &r) {
//     // ublas::vector<double> aJ2(3), aJ3(3), aJ4(3), aJ5(3), aJ6(3);
//     ublas::vector<double> aJ2(3);
//     double Re = 6378.14;
//     double J2 = 0.001082;              // J2 value
//     double J3 = -2.33936e-3 * J2;      // J3 value
//     double J4 = -1.49601e-3 * J2;      // J4 value
//     double J5 = -0.20995e-3 * J2;      // J5 value
//     double J6 = 0.49941e-3 * J2;       // J6 value

//     // Parallel computation of each perturbation
//     tbb::parallel_invoke(
//         // J2 perturbation acceleration
//         [&] {
//             double aJ2_factor = -1.5 * J2 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 2);
//             double aJ2_common = (1 - 5 * std::pow(r(2), 2) / std::pow(r_bar, 2));
//             aJ2(0) = aJ2_factor * aJ2_common * r(0) / r_bar;
//             aJ2(1) = aJ2_factor * aJ2_common * r(1) / r_bar;
//             aJ2(2) = aJ2_factor * (3 - 5 * std::pow(r(2), 2) / std::pow(r_bar, 2)) * r(2) / r_bar;
//         }
//         // // J3 perturbation acceleration
//         // [&] {
//         //     double aJ3_factor = 0.5 * J3 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 3);
//         //     double aJ3_common = 5 * (7 * std::pow(r(2), 3) / std::pow(r_bar, 3) - 3 * r(2) / r_bar);
//         //     aJ3(0) = aJ3_factor * aJ3_common * r(0) / r_bar;
//         //     aJ3(1) = aJ3_factor * aJ3_common * r(1) / r_bar;
//         //     aJ3(2) = aJ3_factor * 3 * (1 - 10 * std::pow(r(2), 2) / std::pow(r_bar, 2) + (35 * std::pow(r(2), 4)) / (3 * std::pow(r_bar, 4)));
//         // },
//         // // J4 perturbation acceleration
//         // [&] {
//         //     double aJ4_factor = (5.0 / 8.0) * J4 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 4);
//         //     double aJ4_common = (3 - 42 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 63 * std::pow(r(2), 4) / std::pow(r_bar, 4));
//         //     aJ4(0) = aJ4_factor * aJ4_common * r(0) / r_bar;
//         //     aJ4(1) = aJ4_factor * aJ4_common * r(1) / r_bar;
//         //     aJ4(2) = aJ4_factor * (15 - 70 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 63 * std::pow(r(2), 4) / std::pow(r_bar, 4)) * r(2) / r_bar;
//         // },
//         // // J5 perturbation acceleration
//         // [&] {
//         //     double aJ5_factor = (1.0 / 8.0) * J5 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 5);
//         //     double aJ5_common = 3 * (35 * r(2) / r_bar - 210 * std::pow(r(2), 3) / std::pow(r_bar, 3) + 231 * std::pow(r(2), 5) / std::pow(r_bar, 5));
//         //     aJ5(0) = aJ5_factor * aJ5_common * r(0) / r_bar;
//         //     aJ5(1) = aJ5_factor * aJ5_common * r(1) / r_bar;
//         //     aJ5(2) = aJ5_factor * (693 * std::pow(r(2), 6) / std::pow(r_bar, 6) - 945 * std::pow(r(2), 4) / std::pow(r_bar, 4) + 315 * std::pow(r(2), 2) / std::pow(r_bar, 2) - 15);
//         // },
//         // // J6 perturbation acceleration
//         // [&] {
//         //     double aJ6_factor = -(1.0 / 16.0) * J6 * (mu / std::pow(r_bar, 2)) * std::pow(Re / r_bar, 6);
//         //     double aJ6_common = (35 - 945 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 3465 * std::pow(r(2), 4) / std::pow(r_bar, 4) - 3003 * std::pow(r(2), 6) / std::pow(r_bar, 6));
//         //     aJ6(0) = aJ6_factor * aJ6_common * r(0) / r_bar;
//         //     aJ6(1) = aJ6_factor * aJ6_common * r(1) / r_bar;
//         //     aJ6(2) = aJ6_factor * (245 - 2205 * std::pow(r(2), 2) / std::pow(r_bar, 2) + 4851 * std::pow(r(2), 4) / std::pow(r_bar, 4) - 3003 * std::pow(r(2), 6) / std::pow(r_bar, 6)) * r(2) / r_bar;
//         // }
//     );

//     // Summing up all perturbation accelerations
//     // ublas::vector<double> aJ_sum = aJ2 + aJ3 + aJ4 + aJ5 + aJ6;
//     ublas::vector<double> aJ_sum = aJ2;

//     return aJ_sum;
// }

// Function to compute perturbations
// ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double jdut1, double B_C) {

//     iau80data iau80arr;
//     eOpt opt;

//     ublas::vector<double> r_eci(3);
//     r_eci(0) = rx;
//     r_eci(1) = ry;
//     r_eci(2) = rz;

//     ublas::vector<double> v_eci(3);
//     v_eci(0) = vx;
//     v_eci(1) = vy;
//     v_eci(2) = vz;

//     double mu_E = 3.986004418e5;
//     double ttt = (jdut1 - 2451545.0) / 36525.0;

//     // Example values for lod, xp, yp, eqeterms, ddpsi, ddeps
//     double lod = -0.0008267;  // Example value
//     double xp = 5.959620656e-07;  // Example value
//     double yp = 2.322330255e-06;  // Example value
//     int eqeterms = 2;  // Example value


//     // std::cout << "yp:" << 2.322330255e-06 << std::endl;

//     double conv = M_PI / (180.0 * 3600.0);
//     double ddpsi = -0.052195 * conv;  // Example value
//     double ddeps = -0.003875 * conv;  // Example value

//     // Transform from ECI to ECEF
//     ublas::vector<double> r_ecef = r_eci;  // Placeholder, actual transformation needed
//     ublas::vector<double> v_ecef = v_eci;  // Placeholder, actual transformation needed

//     double reci[3], veci[3], aeci[3];
// 	double recef[3], vecef[3], aecef[3];

//     ASTROFUNCTIONS::iau80in(iau80arr);
//     opt = e80;

//     COORDINATESYSTEM::eci_2_ecef(reci, veci, aeci, recef, vecef, aecef, iau80arr, e80, ttt, ddpsi, ddeps, jdut1, lod, xp, yp);
  

//     // // Atmospheric Drag
//     double rad = norm_2(r_eci);
//     // double rho_val = 1.0;  // Placeholder, actual atmospheric model needed
//     // double bc = B_C;

//     // ublas::vector<double> acc_drag = atmospheric_drag(r_ecef, v_ecef, bc, rho_val);

//     // Gravitational Perturbations
//     ublas::vector<double> aJ = gravitational_perturbations(mu_E, rad, r_ecef);

//     // std::cout << "aJ(0)--- = " << aJ(0) << std::endl;
//     // std::cout << "aJ(1)--- = " << aJ(1) << std::endl;
//     // std::cout << "aJ(2)--- = " << aJ(2) << std::endl;

//     // Sum of perturbations
//     // ublas::vector<double> acc_total = acc_drag + aJ;
//     ublas::vector<double> acc_total = aJ;

//     return acc_total;
// }




ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double B_C) {

    ublas::vector<double> r_ecef(3);
    r_ecef(0) = rx;
    r_ecef(1) = ry;
    r_ecef(2) = rz;

    ublas::vector<double> v_ecef(3);
    v_ecef(0) = vx;
    v_ecef(1) = vy;
    v_ecef(2) = vz;

    // // Atmospheric Drag
    double rad = norm_2(r_ecef);
    double mu_E = 3.986004418e5;
    // double rho_val = 1.0;
    // double bc = B_C;
    double BStar = B_C;

    // ublas::vector<double> acc_drag = atmospheric_drag(r_ecef, v_ecef, bc, rho_val);
    ublas::vector<double> acc_drag = drag_perturbations(r_ecef, v_ecef, BStar)

    // Gravitational Perturbations
    ublas::vector<double> aJ = gravitational_perturbations(mu_E, rad, r_ecef);

    // std::cout << "aJ(0)--- = " << aJ(0) << std::endl;
    // std::cout << "aJ(1)--- = " << aJ(1) << std::endl;
    // std::cout << "aJ(2)--- = " << aJ(2) << std::endl;

    // Sum of perturbations
    ublas::vector<double> acc_total = acc_drag + aJ;
    // ublas::vector<double> acc_total = aJ;

    return acc_total;
}











