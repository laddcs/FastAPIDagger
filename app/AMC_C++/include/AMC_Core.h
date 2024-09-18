#ifndef _AMC_Core_h_
#define _AMC_Core_h_

#include <vector>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/ublas/matrix.hpp>


using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;

struct Params {
    int cores;
    int Initial_Ensemble_size;
    int Number_Resample_Bootstrap;
    int Accuracy_check_frequency;
    double Accuracy_Percent_Bound;
    double Accuracy_Upper_Bound;
    double Accuracy_Lower_Bound;
    //
    int time_vector_len;
    double Initial_Time;
    double Final_Time;
    std::vector<double> time_vector;
    //
    double mu_rv[6];
    double covar_rv[6];
    //
    int year;
    int month;
    int day;
    int hour;
    int minute;
    double seconds;
    int dimensions;
    double dim_noise;
    //
    double atol;
    double rtol;
};

struct MonteCarloSample {
        ublas::matrix<double> Initial_Sample;
        ublas::matrix<double> Initial_Ensamble;
        ublas::matrix<double> Propagated_Particles;
        ublas::vector<double> QoI;
        ublas::matrix<double> Old_Sam_U;
        ublas::vector<double> Discrepency;
        // double Discrepency = 0;
        // double Part_1 = 0;
        // double Part_2 = 0;
        double Accuracy = 0;
    };



void AMC_Core_function
(
    const Params& par
);

#endif