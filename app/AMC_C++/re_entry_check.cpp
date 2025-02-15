#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <math.h>
#include <iomanip> 
#include <unordered_map>
#include <chrono>


#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/ublas/operation.hpp>


#include "fun.h"
#include "SGP4.h"
#include "Astro_Functions.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include "AMC_Core.h"
#include "Perturbations.h"

namespace ublas = boost::numeric::ublas;
using namespace MatrixLib;
using namespace COORDINATESYSTEM;

#define _USE_MATH_DEFINES
# define M_PI 3.14159265358979323846  /* M_PI */

const std::string tle_filename = "../input_tle.txt";
double BC = get_Bstar_from_TLE(tle_filename);

int main() {
    //----------------------Position and Velocity vector from TLE--------------------//
    double reci[3];
	double veci[3];
    double aeci[3];

   
    double p, a, ecc, incl, node, argp, nu, m, arglat, truelon, lonper, omega;
    double sec_r;
    int  year_r; int mon_r; int day_r; int hr_r; int minute_r;

    COORDINATESYSTEM::tle_2_eci(reci, veci, aeci, sec_r, year_r, mon_r, day_r, hr_r, minute_r);


    SGP4Funcs::rv2coe_SGP4(reci, veci, 398600.4418, p, a, ecc, incl, omega, argp, nu, m, arglat, truelon, lonper);

    // if ()

    double r_p = a*(1 - ecc);
    double r_a = a*(1 + ecc);

    double RE = 6378.137;
    double alt_h = 150;

    std::ofstream outfile("re_entry_check.txt");

    if(r_p < RE + alt_h){
        std::cout << "---- Re-entry Detected!!! ----" << "\n";
        outfile << "**************************************" << "\n";
        outfile << "*                                    *" << "\n";
        outfile << "*        Re-entry Detected!!!        *" << "\n";
        outfile << "*                                    *" << "\n";
        outfile << "**************************************" << "\n";
        if (BC == 0) {
            std::cout << "Warning: Bstar value is 0." << "\n";
            outfile << "Warning: Bstar value is 0." << "\n";
        }
    }
    else{
        std::cout << "---- Re-entry not Detected. Please input a valid re-entry TLE ----" << "\n";
        outfile << "**************************************************************************" << "\n";
        outfile << "*                                                                        *" << "\n";
        outfile << "*        Re-entry not Detected. Please input a valid re-entry TLE        *" << "\n";
        outfile << "*                                                                        *" << "\n";
        outfile << "**************************************************************************" << "\n";
        if (BC == 0) {
            std::cout << "Warning: Bstar value is 0." << "\n";
            outfile << "Warning: Bstar value is 0." << "\n";
        }
    }

    outfile.close();
}
