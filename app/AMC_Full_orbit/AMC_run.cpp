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


namespace ublas = boost::numeric::ublas;
#include "fun.h"
#include "SGP4.h"
#include "Astro_Functions.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include "AMC_Core.h"


using namespace MatrixLib;
using namespace COORDINATESYSTEM;

#define _USE_MATH_DEFINES
# define M_PI 3.14159265358979323846  /* M_PI */



int main() {

    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();


    //----------------------Position and Velocity vector from TLE--------------------//
    double reci[3];
	double veci[3];
    double aeci[3];

   
    double p, a, ecc, incl, node, argp, nu, m, arglat, truelon, lonper, omega;
    double sec_r;
    int  year_r; int mon_r; int day_r; int hr_r; int minute_r;

    COORDINATESYSTEM::tle_2_eci(reci, veci, aeci, sec_r, year_r, mon_r, day_r, hr_r, minute_r);


    SGP4Funcs::rv2coe_SGP4(reci, veci, 398600.4418, p, a, ecc, incl, omega, argp, nu, m, arglat, truelon, lonper);

    std::cout << "p: " << p << std::endl;
    std::cout << "a: " << a << std::endl;
    std::cout << "ecc: " << ecc << std::endl;
    std::cout << "incl: " << incl << std::endl;
    std::cout << "omega: " << omega << std::endl;
    std::cout << "argp: " << argp << std::endl;
    std::cout << "nu: " << nu << std::endl;

    //-------------AMC Parameters-------------//

    // std::ifstream infile("../config.txt");
    // int intValue;``
    // infile >> intValue;


    //-----------User_defined_parameters_for_AMC------------//
    std::unordered_map<std::string, std::string> config = ASTROFUNCTIONS::parseConfigFile("../config.txt");
    int intVar = std::stoi(config["INII_ENSEMBLE_SIZE"]);

    Params param;
    param.Initial_Ensemble_size = std::stoi(config["INII_ENSEMBLE_SIZE"]);
    param.Number_Resample_Bootstrap = std::stoi(config["NUMBER_BOOTSTRAP_RESAMPLE"]);
    param.Accuracy_check_frequency = std::stoi(config["ACCURACY_CHECK_FREQUENCY"]);
    param.Accuracy_Percent_Bound = std::stod(config["ACCURACY_PERCENT_BOUND"]);
    param.Accuracy_Upper_Bound = std::stod(config["ACCURACY_UPPER_BOUND"]);
    param.Accuracy_Lower_Bound = std::stod(config["ACCURACY_LOWER_BOUND"]);

    //------
    param.Initial_Time = std::stod(config["Initial_Time"]);
    param.Final_Time = std::stod(config["Final_Time"]);
    param.time_vector_len = std::stod(config["Number_Time_Steps"]) + 1;
    param.time_vector = MatrixLib::linspace(param.Initial_Time, param.Final_Time, param.time_vector_len);
    // ASTROFUNCTIONS::print_vector(param.time_vector);

    
    //------
    param.mu_rv[0] = reci[0];
    param.mu_rv[1] = reci[1];
    param.mu_rv[2] = reci[2];
    param.mu_rv[3] = veci[0];
    param.mu_rv[4] = veci[1];
    param.mu_rv[5] = veci[2];

    param.covar_rv[0] = std::stod(config["cover_rv_rx"]);
    param.covar_rv[1] = std::stod(config["cover_rv_ry"]);
    param.covar_rv[2] = std::stod(config["cover_rv_rz"]);
    param.covar_rv[3] = std::stod(config["cover_rv_vx"]);
    param.covar_rv[4] = std::stod(config["cover_rv_vy"]);
    param.covar_rv[5] = std::stod(config["cover_rv_vz"]);

    param.year = year_r;
    param.month = mon_r;
    param.day = day_r;
    param.hour = hr_r;
    param.minute = minute_r;
    param.seconds = sec_r;
    param.dimensions = 6;
    param.dim_noise = 0.0; 


    param.atol = std::stod(config["atol"]);
    param.rtol = std::stod(config["rtol"]);


    AMC_Core_function(param);

    // std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();

    // std::cout << "Time difference = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count()/1e6 << " sec" << std::endl;


    return 0;
}
