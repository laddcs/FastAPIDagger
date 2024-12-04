#include <iostream>
#include <boost/numeric/ublas/vector.hpp>

#include "Astro_Coordinate_Conversion.h"
#include "Perturbations.h"

namespace ublas = boost::numeric::ublas;
using namespace COORDINATESYSTEM;

int main() {
    const std::string tle_filename = "input_tle.txt";
    double BC = get_Bstar_from_TLE(tle_filename);

    double reci[3];
	double veci[3];
    double aeci[3];

    double sec_r;
    int  year_r; int mon_r; int day_r; int hr_r; int minute_r;

    COORDINATESYSTEM::tle_2_eci(reci, veci, aeci, sec_r, year_r, mon_r, day_r, hr_r, minute_r);

    ublas::vector<double> x(6);
    x[0] = reci[0];
    x[1] = reci[1];
    x[2] = reci[2];
    x[3] = veci[0];
    x[4] = veci[1];
    x[5] = veci[2];

    ublas::vector<double> perturbing_accelerations = Perturbations(x[0], x[1], x[2], x[3], x[4], x[5], BC);

    std::cout << "perturbing_accelerations: " << perturbing_accelerations << "\n";

    return 0;
}
