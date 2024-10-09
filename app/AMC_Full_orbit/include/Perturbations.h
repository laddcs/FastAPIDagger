#ifndef PERTURBATIONS_H
#define PERTURBATIONS_H
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>

using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;


// ublas::vector<double> atmospheric_drag(const ublas::vector<double> &r_ecef, const ublas::vector<double> &v_ecef, double B, double rho);

// ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double jdt, double B_C);
ublas::vector<double> atmospheric_drag(const ublas::vector<double> &r_ecef, const ublas::vector<double> &v_ecef, double B, double jdvec_integrator, const ublas::matrix<double>& msis);

ublas::vector<double> Perturbations(double rx, double ry, double rz, double vx, double vy, double vz, double B_C, double jdvec_integrator, const ublas::matrix<double>& msis);

ublas::vector<double> gravitational_perturbations(double mu, double r_bar, const ublas::vector<double> &r);

#endif 
