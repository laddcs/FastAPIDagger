#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <math.h>
#include <iomanip> 
#include <tbb/tbb.h>
#include <list>
#include <map>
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
#include "AMC_Sub_functions.h"
#include "QoI_Functions.h"
#include "Propagator.h"





// namespace ublas = boost::numeric::ublas;
using namespace boost::numeric::ublas;


using namespace MatrixLib;
using namespace COORDINATESYSTEM;

#define _USE_MATH_DEFINES
#define M_PI 3.14159265358979323846  /* M_PI */




void AMC_Core_function
(
    const Params& par
)
{
    // std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

    std::cout << "Initial_Ensemble_size: " << par.Initial_Ensemble_size << std::endl;
    std::cout << "Number_Resample_Bootstrap: " << par.Number_Resample_Bootstrap << std::endl;
    std::cout << "Accuracy_check_frequency: " << par.Accuracy_check_frequency << std::endl;
    std::cout << "Accuracy_Percent_Bound: " << par.Accuracy_Percent_Bound << std::endl;
    std::cout << "Accuracy_Upper_Bound: " << par.Accuracy_Upper_Bound << std::endl;
    std::cout << "Accuracy_Lower_Bound: " << par.Accuracy_Lower_Bound << std::endl;

    std::cout << "Final_Time: " << par.Final_Time << std::endl;


    std::cout << "MU_Pos_vector: " << par.mu_rv[0] << " " << par.mu_rv[1] << " " << par.mu_rv[2] << std::endl;
    std::cout << "MU_Vel_vector: " << par.mu_rv[3] << " " << par.mu_rv[4] << " " << par.mu_rv[5] << std::endl;

    std::cout << "Covar_pos: " << par.covar_rv[0] << " " << par.covar_rv[1] << " " << par.covar_rv[2] << std::endl;
    std::cout << "Covar_vel: " << par.covar_rv[3] << " " << par.covar_rv[4] << " " << par.covar_rv[5] << std::endl;


    std::cout << "par.year--: " <<  par.year << std::endl;
    std::cout << "par.month: " <<  par.month << std::endl;
    std::cout << "par.day: " <<  par.day << std::endl;
    std::cout << "par.hour: " <<  par.hour << std::endl;
    std::cout << "par.minute: " <<  par.minute << std::endl;
    std::cout << "par.seconds " << par.seconds << std::endl;

    std::vector<double> a_low(par.dimensions, 0.0); // initializes all elements to 1.0
    std::vector<double> b_low(par.dimensions, 1.0); // initializes all elements to 1.0

    // Print the vector
    for (const auto& val : a_low) {
        std::cout << val << " ";
    }
    for (const auto& val : b_low) {
        std::cout << val << " ";
    }


    matrix<double> Initial_Sample = AMC_Functions::lhsu(a_low, b_low, par.Initial_Ensemble_size);

    // // Print the result matrix

    // std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

    double Discrp, Discrp_pt1, Discrp_pt2;
    std::tie(Discrp, Discrp_pt1, Discrp_pt2) = AMC_Functions::total_discrepancy_compute(Initial_Sample);

    // std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();

    // std::cout << "Time difference = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count()/1e6 << " sec" << std::endl;

    std::chrono::steady_clock::time_point begin1 = std::chrono::steady_clock::now();


    std::cout << "Discrepancy: " << Discrp << std::endl;
    std::cout << "Discrepancy Part 1: " << Discrp_pt1 << std::endl;
    std::cout << "Discrepancy Part 2: " << Discrp_pt2 << std::endl;
    ublas::vector<double> discrep_0(3); 
    discrep_0(0) = Discrp;
    discrep_0(1) = Discrp_pt1;
    discrep_0(2) = Discrp_pt2;

    ublas::matrix<double> Initial_Ensamble = AMC_Functions::Phase_Space_Map(Initial_Sample, "Normal", par.mu_rv, par.covar_rv);

    // for (size_t i = 0; i < Initial_Ensamble.size1(); ++i)
    // {
    //     std::cout << Initial_Ensamble(i,0) << " " << Initial_Ensamble(i,1) << " " << Initial_Ensamble(i,2) << std::endl;
    // }



    // QoI type 1
    ublas::vector<double> QoI = QoI_Def::QoI_Func(Initial_Ensamble, par.mu_rv);
    // for (std::size_t j = 0; j < QoI.size(); ++j) {
    //     std::cout << QoI(j) << "   ";
    // }

    double Accuracy = AMC_Functions::Acc_bstrp(QoI, par.Number_Resample_Bootstrap);
    std::cout << "Accuracy: " << Accuracy << std::endl;


    // jday_SGP4(year, mon, day, hr, minute, sec, jd, jdFrac);
    double jd, jdFrac;
    SGP4Funcs::jday_SGP4(par.year, par.month, par.day, par.hour, par.minute, par.seconds, jd, jdFrac);

    std::cout << "jd: " << jd << std::endl;
    std::cout << "jdFrac: " << jdFrac << std::endl;

    ublas::vector<double> jd_vec(par.time_vector_len);
    jd_vec(0) = jd + jdFrac;


    // struct MonteCarloSample {
    //     ublas::matrix<double> Initial_Sample;
    //     ublas::matrix<double> Initial_Ensamble;
    //     ublas::matrix<double> Propagated_Particles;
    //     ublas::vector<double> QoI;
    //     ublas::matrix<double> Old_Sam_U;
    //     ublas::vector<double> Discrepency;
    //     // double Discrepency = 0;
    //     // double Part_1 = 0;
    //     // double Part_2 = 0;
    //     double Accuracy = 0;
    // };

    std::vector<MonteCarloSample> Monte_Carlo_Sample(par.time_vector_len);

    std::cout << "par.dimensions-------------------: " << par.dimensions << std::endl;
    std::cout << "par.dim_noise--------------------: " << par.dim_noise << std::endl;


    // Initialize Monte Carlo sample
    for (int time_index = 0; time_index < par.time_vector_len; ++time_index) {
        Monte_Carlo_Sample[time_index].Initial_Sample = ublas::zero_matrix<double>(Initial_Ensamble.size1(), Initial_Sample.size2());
        Monte_Carlo_Sample[time_index].Initial_Ensamble = ublas::zero_matrix<double>(Initial_Ensamble.size1(), Initial_Ensamble.size2());
        Monte_Carlo_Sample[time_index].Propagated_Particles = ublas::zero_matrix<double>(Initial_Ensamble.size1(), Initial_Ensamble.size2());
        Monte_Carlo_Sample[time_index].QoI = ublas::zero_vector<double>(Initial_Ensamble.size1());
        // Monte_Carlo_Sample[time_index].Old_Sam_U = ublas::scalar_matrix<double>(par.dimensions + par.dim_noise, std::nan(""));
        Monte_Carlo_Sample[time_index].Old_Sam_U = ublas::scalar_matrix<double>(par.dimensions + par.dim_noise, 1);
        Monte_Carlo_Sample[time_index].Discrepency = ublas::zero_vector<double>(3);
    }

    Monte_Carlo_Sample[0].Initial_Sample = Initial_Sample;
    Monte_Carlo_Sample[0].Initial_Ensamble = Initial_Ensamble;
    Monte_Carlo_Sample[0].Propagated_Particles = Initial_Ensamble;
    Monte_Carlo_Sample[0].Accuracy = Accuracy;  // Example value
    Monte_Carlo_Sample[0].QoI = QoI;
    Monte_Carlo_Sample[0].Discrepency = discrep_0;
    Monte_Carlo_Sample[0].Old_Sam_U = Initial_Sample;

    MonteCarloSample Monte_Carlo_loop;

    ublas::matrix<double> Removed_Particles;

    // Simulation parameters
    double Current_Accuracy = Accuracy;
    // std::map<std::string, double> Propagator_Inputs;
    struct PropagatorInputs {
        double init_T = 0.0;
        double final_T = 0.0;
    };
    
    ublas::vector<double> B_C(6);  // Example value
    int rand_particle = 0;


    for (size_t i = 0; i < 3; ++i)
    {
        std::cout << Monte_Carlo_Sample[0].Discrepency(i) << std::endl;
    }


    //-------
    std::random_device seed;
    std::mt19937 gen{seed()}; // seed the generator
    std::uniform_int_distribution<> dist{1, Initial_Ensamble.size1()-1}; // set min and max
    int rand_int = dist(gen); // generate number
    std::cout << "Computer guess: " << rand_int << '\n';

    /**********************************************************************/
    /*                                                                    */
    /*                         Main_Loop_Begin                            */
    /*                                                                    */
    /**********************************************************************/

    // for (size_t i = 0; i < Initial_Ensamble.size1(); ++i)
    // {
    //     std::cout << Initial_Ensamble(i,0) << " " << Initial_Ensamble(i,1) << " " << Initial_Ensamble(i,2) << std::endl;
    // }


    // std::chrono::steady_clock::time_point begin1 = std::chrono::steady_clock::now();

    double Init_Time, Fin_Time;

    for (size_t Current_time_index = 0; Current_time_index < par.time_vector_len; ++Current_time_index) {

            if (Current_time_index > 0){

                jd_vec(Current_time_index) = jd_vec(0) + par.time_vector[Current_time_index-1]/86400.0;
            }
            
            // std::cout << "Current_time: " << Current_time_index << " " << par.time_vector[Current_time_index] << std::endl;
            // std::cout << "jd_vec------: " << jd_vec(Current_time_index) << std::endl;

            if (Current_time_index == 0) {
                // Initial time setup
                Init_Time = 0.0;
                Fin_Time = 0.0;
            } else {

                Init_Time = par.time_vector[Current_time_index - 1];
                Fin_Time = par.time_vector[Current_time_index];


                // --------------------------------------------- //
        

                Monte_Carlo_Sample[Current_time_index].Discrepency = Monte_Carlo_Sample[Current_time_index - 1].Discrepency; 
                Monte_Carlo_Sample[Current_time_index].Initial_Sample = Monte_Carlo_Sample[Current_time_index - 1].Initial_Sample; 
                Monte_Carlo_Sample[Current_time_index].Initial_Ensamble = Monte_Carlo_Sample[Current_time_index - 1].Initial_Ensamble; 
                Monte_Carlo_Sample[Current_time_index].Initial_Ensamble = Monte_Carlo_Sample[Current_time_index - 1].Initial_Ensamble; 
                
                // // Propagate(current_particles, prev_particles, Propagator_Inputs.at("Initial_Time")(0,0), Propagator_Inputs.at("Final_Time")(0,0));

                // Propagator_param odeint_output = Propagator(Propagator_Inputs.init_T, Propagator_Inputs.final_T, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles);

                // Propagator_param odeint_output = Propagator_Adaptive(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles, par.atol, par.rtol, rand_int, jd_vec(Current_time_index));
                
                // Propagator_param odeint_output = Propagator_Parallel_Adaptive(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles,
                //                                                                  par.atol, par.rtol, rand_int, jd_vec(Current_time_index));

                // Propagator_param odeint_output = Propagator_Parallel_Adaptive_fixed(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles,
                                                                                //  par.atol, par.rtol, rand_int, jd_vec(Current_time_index));                                                                 

                // Propagator_param odeint_output = Propagator_sundials(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles, par.atol, par.rtol, jd_vec(Current_time_index));
// std::cout << "------------: " << '\n';
                // Propagator_param odeint_output = Propagator_sundials_parallel(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles, par.atol, par.rtol, rand_int, jd_vec(Current_time_index));

                Propagator_param odeint_output = Propagator_sundials_parallel_adaptive(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles, par.atol, par.rtol, rand_int, jd_vec(Current_time_index));
                

                // odeint_output_mat = ublas::zero_matrix<double>(Initial_Ensamble.size1(), Initial_Ensamble.size2());
                // odeint_output_mat = Monte_Carlo_Sample[Current_time_index].Propagated_Particles;
                Monte_Carlo_Sample[Current_time_index].Propagated_Particles = odeint_output.ode_out;

                //------------------------------
                Monte_Carlo_Sample[Current_time_index].QoI = QoI_Def::QoI_Func(Monte_Carlo_Sample[Current_time_index].Propagated_Particles, par.mu_rv);
                Monte_Carlo_Sample[Current_time_index].Accuracy = AMC_Functions::Acc_bstrp(QoI, par.Number_Resample_Bootstrap);
                Current_Accuracy = Monte_Carlo_Sample[Current_time_index].Accuracy*0.00000000001;

                // std::cout << "Current_Accuracy: " << Current_Accuracy << std::endl;

                Particle_Addition_output out;

                if (Current_Accuracy > par.Accuracy_Upper_Bound){
                    std::cout << "Adding particles" << std::endl;
                
                    // out = AMC_Functions::Particle_Addition(Current_time_index, Monte_Carlo_Sample, Removed_Particles, par);
                    // # needed for spmd
                    // Old_Sam_U_stored = out['New_Sam_U']
                }
                else if (Current_Accuracy < par.Accuracy_Lower_Bound){
                    std::cout << "This should have never happened, entered particle removal section" << std::endl;
                    // out = Particle_Removal(Monte_Carlo_Sample)
                }
                else{  
                    Monte_Carlo_loop.Accuracy = Current_Accuracy;
                    out = AMC_Functions::Particle_Addition(Current_time_index, Monte_Carlo_loop , Removed_Particles, par);
                    // out = AMC_Functions::Particle_Addition(Current_time_index);
                    // std::cout << "Adding particles " << out.ct << std::endl;

                };

                // std::cout << "Adding particles " << out.ct << std::endl;

                // Monte_Carlo_Sample[Current_time_index].Initial_Sample = out.Initial_Sample;
                // Monte_Carlo_Sample[Current_time_index].Initial_Ensamble = out.Initial_Ensamble;
                // Monte_Carlo_Sample[Current_time_index].Propagated_Particles = out.Propagated_Particles;
                // Monte_Carlo_Sample[Current_time_index].Discrep_vals = out.Discrep_vals;
                // Monte_Carlo_Sample[Current_time_index].Accuracy = out.Accuracy;
                // Monte_Carlo_Sample[Current_time_index].QoI = out.QoI;


                //------------------------------
                ublas::vector<double> discrep_i(3); 
                discrep_i(0) = Monte_Carlo_Sample[Current_time_index - 1].Discrepency(0)+10;
                discrep_i(1) = Monte_Carlo_Sample[Current_time_index - 1].Discrepency(1)+10;
                discrep_i(2) = Monte_Carlo_Sample[Current_time_index - 1].Discrepency(2)+10;
                Monte_Carlo_Sample[Current_time_index].Discrepency = discrep_i;
            }

            // std::cout << "Current_time: " << Current_time_index << " " << Fin_Time << std::endl;
            // std::cout << "jd_vec------: " << jd_vec(Current_time_index) << std::endl;


    }
    std::cout << " ----------------- " << std::endl;

    std::chrono::steady_clock::time_point end1 = std::chrono::steady_clock::now();

    std::cout << "Time difference = " << std::chrono::duration_cast<std::chrono::microseconds>(end1 - begin1).count()/1e6 << " sec" << std::endl;


    // for (int time_index = 0; time_index < par.time_vector_len; ++time_index) 
    // {
    //     std::cout << Monte_Carlo_Sample[time_index].Discrepency(0) << " " << Monte_Carlo_Sample[time_index].Discrepency(1) << " " << Monte_Carlo_Sample[time_index].Discrepency(2) << std::endl;
    // }



}
