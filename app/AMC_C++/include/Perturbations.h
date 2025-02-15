#ifndef PERTURBATIONS_H
#define PERTURBATIONS_H
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <iostream>

using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;


double get_Bstar_from_TLE(const std::string& fname);

ublas::vector<double> cross_product(const ublas::vector<double>& a, const ublas::vector<double>& b);

double USSA76_atmosphere(double z);

ublas::vector<double> drag_perturbations(const ublas::vector<double> &r_ecef, const ublas::vector<double> &v_ecef, double BStar);

// ublas::vector<double> atmospheric_drag(const ublas::vector<double> &r_ecef, const ublas::vector<double> &v_ecef, double B, double rho);

// ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double jdt, double B_C);

ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double B_C);


ublas::vector<double> gravitational_perturbations(double mu, double r_bar, const ublas::vector<double> &r);



#endif 
