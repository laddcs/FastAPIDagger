#ifndef PROPAGATOR_H
#define PROPAGATOR_H
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>

using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;

struct Propagator_param {

    ublas::matrix<double> ode_out;
};

Propagator_param Propagator_Adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt);

Propagator_param Propagator_fixed(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt);

Propagator_param Propagator_Parallel_Adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdut1);

// Propagator_param Propagator_Parallel_Adaptive_fixed(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt);



Propagator_param Propagator_sundials(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt);

Propagator_param Propagator_sundials_parallel(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt);

Propagator_param Propagator_sundials_parallel_adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int,double jdt);


// Propagator_param Propagator_sundials_MPI(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt);


#endif 
