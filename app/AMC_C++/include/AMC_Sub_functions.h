#ifndef _AMC_SUB_FUNCTIONS_h_
#define _AMC_SUB_FUNCTIONS_h_

#include <vector>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/ublas/matrix_proxy.hpp>
#include <tuple>
#include "AMC_Core.h"


using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;

struct Particle_Addition_output {

    // ublas::matrix<double> PA_out;
    int ct;
};


namespace AMC_Functions
{
     matrix<double> lhsu
    (
        const std::vector<double>& xmin, const std::vector<double>& xmax, int nsample
    );


    std::tuple<double, double, double> total_discrepancy_compute
    (
        // const std::vector<std::vector<double>>& Sample_Particles
        const ublas::matrix<double>& Sample_Particles
    );

    std::tuple<double, double, double> discrepancy_compute
    (
        const ublas::matrix<double>& U_O, 
        int N, 
        double Prev_Discrp_pt1, double Prev_Discrp_pt2
    );

    // ublas::matrix<double> Phase_Space_Map
    // (
    //     const ublas::matrix<double>& Particles, 
    //     const std::string& Distribution_Type, 
    //     const std::vector<double>& Distribution_Parameters
    // );

    ublas::matrix<double> Phase_Space_Map
    (
        const ublas::matrix<double>& Particles, 
        const std::string& Distribution_Type, 
        const double* Distribution_Parameters,
        const double* Distribution_Parameters2
    );

    double calculateMean
    (
        const ublas::vector<double>& vec
    ); 

    double Acc_bstrp
    (
        const ublas::vector<double>& data, 
        int n_resamples
    );

    Particle_Addition_output Particle_Addition(int Ct_index, const MonteCarloSample& Monte_Carlo_loop, ublas::matrix<double> Removed_Particles, const Params& par);
        // Particle_Addition_output Particle_Addition(int Ct_index);

    
}


#endif