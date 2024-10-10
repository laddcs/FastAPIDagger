#include <iostream>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <cmath>
#include <tbb/tbb.h>

#include "Astro_Functions.h"
#include "Perturbations.h"

#include "MatrixOperations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include "SGP4.h"


// iau80data iau80arr;
// eOpt opt;

namespace ublas = boost::numeric::ublas;

// Function to compute atmospheric drag
ublas::vector<double> atmospheric_drag(const ublas::vector<double> &r_ecef, const ublas::vector<double> &v_ecef, double B, double jdvec_integrator, const ublas::matrix<double>& msis) {
    //---------Convert_full_JD_to_jd_and_jdfrac-----------//
    double jjd, jjdfr;

    ASTROFUNCTIONS::full_JD_to_jd_and_jdfrac(jdvec_integrator, jjd, jjdfr);

    int year, mon, day, hr, minute;
	double sec;

    ASTROFUNCTIONS::jday_to_date_time(jjd, jjdfr, year, mon, day, hr, minute, sec);

    int nday = ASTROFUNCTIONS::dayOfYear(year, mon, day);

    int yy1, yy2;

    ASTROFUNCTIONS::yyyy2yy(year, yy1, yy2);
    // std::cout << "The number " << year << " is split into: " << yy1 << " and " << yy2 << std::endl;

    //----------------------------Density Calculation------------------------//
    ublas::vector<double> lat_lon_alt = ASTROFUNCTIONS::ecef_to_geodetic_vector(r_ecef);
    int IYD = yy2*1000 + nday;
    int MASS = 48;
    float SEC = (hr * 3600) + (minute * 60) + sec;
    float ALT = lat_lon_alt(2);
    float GLAT = lat_lon_alt(0);
    float glong = lat_lon_alt(1);
    float STL = 0;
    //     std::cout << "ALT " << ALT << " GLAT " << GLAT << " glong " << glong << std::endl;

    // std::cout << "IYD " << IYD << " SEC " << SEC << std::endl;

    // std::cout << "msis size " << msis.size1() << "  " << msis.size2() << std::endl;

    for (size_t h = 0; h < msis.size1(); h++){
       if(msis(h,0) == year && msis(h,1) == mon && msis(h,2) == day){
            // std::cout << msis(h,0) << ", "  << msis(h,1) << ", " << msis(h,2) << ", " << msis(h,3) << ", " << msis(h,4) << "\n";
            float F107A = msis(h,3); 
            float F107 = msis(h,4); 
            float AP = msis(h,13);
       }
    }

    float D[9], T[2];
    
    // gtd8d_(&IYD, &SEC, &ALT, &GLAT, &glong, &STL, &F107A, &F107, &AP, &MASS, D, T);




    ublas::vector<double> v_vec = v_ecef;
    // double v = norm_2(v_vec);
    // return -(0.5) * rho * B * v * v_vec;
    return 0.0*v_vec;
}


// Function to compute gravitational perturbations
ublas::vector<double> gravitational_perturbations(double mu, double r_bar, const ublas::vector<double> &r) {
    ublas::vector<double> aJ_sum(3);
    aJ_sum.clear();
    double Re = 6378.0000014;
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



ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double B_C, double jdvec_integrator, const ublas::matrix<double>& msis) {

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
    double bc = 0;


    

    // ublas::vector<double> acc_drag = atmospheric_drag(r_ecef, v_ecef, bc, rho_val);
    ublas::vector<double> acc_drag = atmospheric_drag(r_ecef, v_ecef, bc, jdvec_integrator, msis);

    // Gravitational Perturbations
    ublas::vector<double> aJ = gravitational_perturbations(mu_E, rad, r_ecef);

    // std::cout << "aJ(0)--- = " << aJ(0) << std::endl;
    // std::cout << "aJ(1)--- = " << aJ(1) << std::endl;
    // std::cout << "aJ(2)--- = " << aJ(2) << std::endl;

    // Sum of perturbations
    // ublas::vector<double> acc_total = acc_drag + aJ;
    ublas::vector<double> acc_total = aJ;

    return acc_total;
}











