#include <iostream>
#include <cmath>
#include <chrono>
#include <cvode/cvode.h>                 // Main integrator header
#include <nvector/nvector_serial.h>       // Serial vector header
#include <sunmatrix/sunmatrix_dense.h>    // Access to dense SUNMatrix
#include <sunlinsol/sunlinsol_dense.h>    // Access to dense SUNLinearSolver
#include <sundials/sundials_types.h>      // Definition of realtype
#include <sundials/sundials_math.h>       // SUNDIALS mathematical functions
#include <tbb/tbb.h>                      // TBB header


#include <sunnonlinsol/sunnonlinsol_newton.h>  // Nonlinear solver: Newton
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>  // Nonlinear solver: Fixed-point

#include "Astro_Functions.h"
#include "Propagator.h"
#include "Perturbations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include <boost/numeric/ublas/matrix.hpp>


using namespace boost::numeric::ublas;


// Define realtype for consistency with SUNDIALS
typedef double sunrealtype;

// RHS function (same as before)
int rhs_function(sunrealtype t, N_Vector y, N_Vector ydot, void *user_data) {
    // Simple harmonic oscillator: y'' + y = 0 -> y1' = y2, y2' = -y1
    sunrealtype *y_data = N_VGetArrayPointer(y);
    sunrealtype *ydot_data = N_VGetArrayPointer(ydot);

    const double mue = 3.986004418e5;
    ydot_data[0] = y_data[3];
    ydot_data[1] = y_data[4];
    ydot_data[2] = y_data[5];

    double radn = std::pow((std::pow(y_data[0], 2) + std::pow(y_data[1], 2) + std::pow(y_data[2], 2)), 1.5);
    ydot_data[3] = ((-mue * y_data[0]) / radn);
    ydot_data[4] = ((-mue * y_data[1]) / radn);
    ydot_data[5] = ((-mue * y_data[2]) / radn);

    return 0;
}

// int main() {

Propagator_param Propagator_sundials(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt)
{

    // std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

    Propagator_param output;

    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

    // Problem parameters
    sunrealtype t0 = ti;                   // Initial time
    sunrealtype t_f = tf;               // Final time
    sunrealtype dt = 5.0;                   // Fixed time step
    sunrealtype reltol = 1.0e-14;           // Relative tolerance
    sunrealtype abstol = 1.0e-16;           // Absolute tolerance

    SUNContext sunctx;
    if (SUNContext_Create(NULL, &sunctx) != 0) {
        std::cerr << "Error creating SUNContext." << std::endl;
        // return -1;
    }

    for (int i = 0; i < ode_in.size1(); ++i) {

        // Initial conditions
        N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
        sunrealtype *y_data = N_VGetArrayPointer(y);

        y_data[0] = ode_in(i, 0);
        y_data[1] = ode_in(i, 1);
        y_data[2] = ode_in(i, 2);
        y_data[3] = ode_in(i, 3);
        y_data[4] = ode_in(i, 4);
        y_data[5] = ode_in(i, 5);



        // Create CVODE solver
        void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
        if (cvode_mem == nullptr) {
            std::cerr << "Error creating CVODE solver." << std::endl;
            // return -1;
        }

        // Initialize CVODE
        if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
            std::cerr << "Error initializing CVODE solver." << std::endl;
            // return -1;
        }

        // Set tolerances
        if (CVodeSStolerances(cvode_mem, reltol, abstol) != CV_SUCCESS) {
            std::cerr << "Error setting tolerances." << std::endl;
            // return -1;
        }

        // Create the SUNMatrix and SUNLinearSolver
        SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
        SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

        // Attach the matrix and solver to the CVODE solver
        if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
            std::cerr << "Error setting the linear solver." << std::endl;
            // return -1;
        }

        // Force CVODE to take only fixed steps
        if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
            std::cerr << "Error setting maximum step size." << std::endl;
            // return -1;
        }

        // Time-stepping loop with fixed step size
        sunrealtype t = t0;
        while (t < t_f) {
            // Integrate up to the next time step
            sunrealtype next_t = t + dt;
            int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

            if (flag < 0) {
                std::cerr << "Error during integration." << std::endl;
                break;
            }

            // Print the current time and state
            // std::cout << "Time: " << t << ", State: ["
            //           << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << "]" << std::endl;

            // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
        }

        // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;

        output.ode_out(i,0) = y_data[0];
        output.ode_out(i,1) = y_data[1];
        output.ode_out(i,2) = y_data[2];

        output.ode_out(i,3) = y_data[3];
        output.ode_out(i,4) = y_data[4];
        output.ode_out(i,5) = y_data[5];

        // std::cout << t << " ----- " << output.ode_out(i,0) << ", " << output.ode_out(i,1) << ", " << output.ode_out(i,2) << std::endl;

        // Free resources
        SUNLinSolFree(LS);
        SUNMatDestroy(A);
        N_VDestroy(y);
        CVodeFree(&cvode_mem);

    }

    // std::cout << " -----oooo---- \n"; 
    return output;

}









Propagator_param Propagator_sundials_parallel(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int,double jdt)
{
    Propagator_param output;
    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

    // std::cout << "-----------------:Here-----------------: " << '\n';

    // Problem parameters
    sunrealtype t0 = ti;                   // Initial time
    sunrealtype t_f = tf;                  // Final time
    sunrealtype dt = 1.0;                  // Fixed time step
    sunrealtype reltol = 1.0e-14;          // Relative tolerance
    sunrealtype abstol = 1.0e-16;          // Absolute tolerance

    SUNContext sunctx;
    if (SUNContext_Create(NULL, &sunctx) != 0) {
        std::cerr << "Error creating SUNContext." << std::endl;
        // return output;
    }

     sunrealtype t_JD = ti;
    // sunrealtype 

    // std::cout << "t_JD: " << t_JD << std::endl;
    // std::cout << "t_f: " << t_f << std::endl;
    while (t_JD < t_f) {
        t_JD = t_JD + dt;
        jdt = jdt + 0.0000115740112960338592529296875;
        // int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

        // if (flag < 0) {
        //     std::cerr << "Error during integration." << std::endl;
        //     break;
        // }
        // std::cout << "jdt---: " << jdt << "      t_JD---: " << t_JD << std::endl;
    }


    


    // Parallelize the loop using TBB
    tbb::parallel_for(tbb::blocked_range<size_t>(0, ode_in.size1()), [&](const tbb::blocked_range<size_t>& range) {
        for (size_t i = range.begin(); i < range.end(); ++i) {

            // Initial conditions
            N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
            sunrealtype *y_data = N_VGetArrayPointer(y);

            y_data[0] = ode_in(i, 0);
            y_data[1] = ode_in(i, 1);
            y_data[2] = ode_in(i, 2);
            y_data[3] = ode_in(i, 3);
            y_data[4] = ode_in(i, 4);
            y_data[5] = ode_in(i, 5);

            // Create CVODE solver
            void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
            if (cvode_mem == nullptr) {
                std::cerr << "Error creating CVODE solver." << std::endl;
                continue;
            }

            // Initialize CVODE
            if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
                std::cerr << "Error initializing CVODE solver." << std::endl;
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }

            // Set tolerances
            if (CVodeSStolerances(cvode_mem, reltol, abstol) != CV_SUCCESS) {
                std::cerr << "Error setting tolerances." << std::endl;
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }
//             std::cout << "Current relative tolerance: " << reltol << std::endl;
// std::cout << "Current absolute tolerance: " << abstol << std::endl;

            // Create the SUNMatrix and SUNLinearSolver
            SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
            SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

            // Attach the matrix and solver to the CVODE solver
            if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
                std::cerr << "Error setting the linear solver." << std::endl;
                SUNLinSolFree(LS);
                SUNMatDestroy(A);
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }

            // Force CVODE to take only fixed steps
            if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
                std::cerr << "Error setting maximum step size." << std::endl;
                SUNLinSolFree(LS);
                SUNMatDestroy(A);
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }

            // Time-stepping loop with fixed step size
            sunrealtype t = t0;
            while (t < t_f) {
                // Integrate up to the next time step
                sunrealtype next_t = t + dt;
                int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

                if (flag < 0) {
                    std::cerr << "Error during integration." << std::endl;
                    break;
                }
            }

            output.ode_out(i, 0) = y_data[0];
            output.ode_out(i, 1) = y_data[1];
            output.ode_out(i, 2) = y_data[2];
            output.ode_out(i, 3) = y_data[3];
            output.ode_out(i, 4) = y_data[4];
            output.ode_out(i, 5) = y_data[5];

            // Free resources
            SUNLinSolFree(LS);
            SUNMatDestroy(A);
            N_VDestroy(y);
            CVodeFree(&cvode_mem);
        }
    });


    /*-------------------------------------*/
    /*-------------------------------------*/
    /*-------------------------------------*/
    

        N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
        sunrealtype *y_data = N_VGetArrayPointer(y);

        y_data[0] = ode_in(rand_int, 0);
        y_data[1] = ode_in(rand_int, 1);
        y_data[2] = ode_in(rand_int, 2);
        y_data[3] = ode_in(rand_int, 3);
        y_data[4] = ode_in(rand_int, 4);
        y_data[5] = ode_in(rand_int, 5);

        void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
        if (cvode_mem == nullptr) {
            std::cerr << "Error creating CVODE solver." << std::endl;
            // return -1;
        }

        if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
            std::cerr << "Error initializing CVODE solver." << std::endl;
            // return -1;
        }

        if (CVodeSStolerances(cvode_mem, reltol, abstol) != CV_SUCCESS) { 
            std::cerr << "Error setting tolerances." << std::endl;
            // return -1;
        }

        SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
        SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

        if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
            std::cerr << "Error setting the linear solver." << std::endl;
            // return -1;
        }

        if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
            std::cerr << "Error setting maximum step size." << std::endl;
            // return -1;
        }

        sunrealtype t = t0;
        while (t < t_f) {
            sunrealtype next_t = t + dt;
            jdt = jdt + 0.0000115740112960338592529296875;
            int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

            if (flag < 0) {
                std::cerr << "Error during integration." << std::endl;
                break;
            }
            // std::cout << "jdt: " << jdt << std::endl;
            // std::cout << t << ", ---- " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << "jdt: " << jdt << std::endl;
            // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << ", " << y_data[3] << ", " << y_data[4] << ", " << y_data[5] << std::endl;
        }


    /*-------------------------------------*/
    /*-------------------------------------*/
    /*-------------------------------------*/

    SUNContext_Free(&sunctx);

    return output;
}

























Propagator_param Propagator_sundials_parallel_adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int,double jdt)
{
    Propagator_param output;
    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());


    // Problem parameters
    sunrealtype t0 = ti;                   // Initial time
    sunrealtype t_f = tf;                  // Final time
    sunrealtype dt = 1.0;                  // Fixed time step
    sunrealtype reltol = 1.0e-14;          // Relative tolerance
    sunrealtype abstol = 1.0e-16;          // Absolute tolerance

    SUNContext sunctx;
    if (SUNContext_Create(NULL, &sunctx) != 0) {
        std::cerr << "Error creating SUNContext." << std::endl;
    }

     sunrealtype t_JD = ti;

    std::vector<double> JD_vector;
    JD_vector.push_back(jdt);
    std::vector<double> TT;
    TT.push_back((jdt - 2451545.0)/36525);

    /*-------------------------------------*/
    /*-------------------------------------*/
    /*-------------------------------------*/
    

        N_Vector y = N_VNew_Serial(6, sunctx);   
        sunrealtype *y_data = N_VGetArrayPointer(y);

        y_data[0] = ode_in(rand_int, 0);
        y_data[1] = ode_in(rand_int, 1);
        y_data[2] = ode_in(rand_int, 2);
        y_data[3] = ode_in(rand_int, 3);
        y_data[4] = ode_in(rand_int, 4);
        y_data[5] = ode_in(rand_int, 5);

    void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
    if (cvode_mem == nullptr) {
        std::cerr << "Error creating CVODE solver." << std::endl;
    }
    if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
        std::cerr << "Error initializing CVODE solver." << std::endl;
    }
    if (CVodeSStolerances(cvode_mem, r_tol, a_tol) != CV_SUCCESS) {
        std::cerr << "Error setting tolerances." << std::endl;
    }
    SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          
    SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  

    if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
        std::cerr << "Error setting the linear solver." << std::endl;
    }

    sunrealtype t = t0;
    double store_T = 0;
    int step_count = 0;
    std::cout << " Initial_time: " << t0 << std::endl;
    std::vector<double> dt_vector;
    while (t < tf) {
                step_count++;

        sunrealtype next_t = std::min(t + 1.0, tf); // Adjust step to not overshoot tf
        int flag = CVode(cvode_mem, next_t, y, &t, CV_ONE_STEP); // Step one step at a time
        if (flag < 0) {
            std::cerr << "Error during integration." << std::endl;
            break;
        }
 
        if (t >= tf) {
            t = tf; 
            CVodeGetDky(cvode_mem, tf, 0, y); // Update state at the exact tf
            // std::cout << "Time----------: " << t << " y[0]: " << y_data[0] << " y[1]: " << y_data[1] << std::endl;
            // std::cout << i << ", current_t: " << t << ", diff: " << t-store_T << std::endl;
            dt_vector.push_back(t-store_T);
            // std::cout << t << ",-- " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
            // std::cout << step_count << ",    current_t: " << t << ",    previous_t: " << store_T << ",    diff: " << t-store_T << std::endl;
            break;
        }

        // std::cout << "Time: " << t << " y[0]: " << y_data[0] << " y[1]: " << y_data[1] << std::endl;
        if (step_count == 1)
        {   dt_vector.push_back(t-t0);
            // if (t-store_T < 1000){
            // std::cout << step_count << ",    current_t: " << t << ",    previous_t: " << t0 << ",    diff: " << t-t0 << std::endl;
            // }
        }
        if (step_count > 1)
        {   dt_vector.push_back(t-store_T);
            // if (t-store_T < 1000){
            // std::cout << step_count << ",    current_t: " << t << ",    previous_t: " << store_T << ",    diff: " << t-store_T << std::endl;
            // }
        }
        // std::cout << t << ", -*- " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;

        store_T = t;
        // step_count++;
    }
    std::cout << " step_count: " << step_count << std::endl;

        //-------ECEF-ECI_conversion_parameters---------//
        double lod = -0.0008267;  
        double xp = 5.959620656e-07;
        double yp = 2.322330255e-06;
        int eqeterms = 2;

        double conv = M_PI / (180.0 * 3600.0);
        double ddpsi = -0.052195 * conv;  
        double ddeps = -0.003875 * conv;  

        iau80data iau80arr;
        eOpt opt;
        ASTROFUNCTIONS::iau80in(iau80arr);
        opt = e80;

        // COORDINATESYSTEM::eci_2_ecef(reci, veci, aeci, recef, vecef, aecef, iau80arr, e80, ttt, ddpsi, ddeps, 2460537, lod, xp, yp);

        //----------------------------------------------//


    int dt_len = dt_vector.size();
    std::cout << " dt_len: " << dt_len << std::endl;
    // std::cout << " JD_vector: " << 0 << " ," << JD_vector[0] << std::endl;
    for (size_t i = 0; i < dt_len; i++)
    {
        // std::cout << " dt_vector: " << i << " ," << dt_vector[i] << std::endl;
        t_JD = t_JD + dt;
        jdt = jdt + dt_vector[i]*0.0000115740112960338592529296875;
        JD_vector.push_back(jdt);
        // double jd_tt = (jdt - 2451545.0)/36525;
        TT.push_back((jdt - 2451545.0)/36525);
        // std::cout << " JD_vector--: " << i << " ," << JD_vector[i+1] << std::endl;
        // std::cout << " TT--: " << i << " ," << TT[i+1] << std::endl;

        // COORDINATESYSTEM::eci_ecef(iau80data &iau80arr, eOpt opt, TT, ddpsi, ddeps, jdut1, lod, xp, yp, cef_eci, eci_ecef);
    }
    std::cout << " JD_vector: " << JD_vector.size() << std::endl;
    std::cout << std::endl << std::endl;

    std::vector<std::vector<double>> ecef_to_eci_mat(dt_len*3, std::vector<double> (3));
    std::vector<std::vector<double>> eci_to_ecef_mat(dt_len*3, std::vector<double> (3));
    for (size_t i = 0; i < dt_len; i++)
    {
        // COORDINATESYSTEM::eci_ecef(iau80arr, e80, TT[i], ddpsi, ddeps, JD_vector[i], lod, xp, yp, ecef_to_eci_mat[i*3+3][3], eci_to_ecef_mat[i*3+3][3]);
        ublas::matrix<double> ecef2eci = COORDINATESYSTEM::ecef_to_eci(iau80arr, e80, TT[i], ddpsi, ddeps, JD_vector[i], lod, xp, yp);

        ecef_to_eci_mat[i*3+0][0] = ecef2eci(0,0); ecef_to_eci_mat[i*3+0][1] = ecef2eci(0,1); ecef_to_eci_mat[i*3+0][2] = ecef2eci(0,2);
        ecef_to_eci_mat[i*3+1][0] = ecef2eci(1,0); ecef_to_eci_mat[i*3+1][1] = ecef2eci(1,1); ecef_to_eci_mat[i*3+1][2] = ecef2eci(1,2);
        ecef_to_eci_mat[i*3+2][0] = ecef2eci(2,0); ecef_to_eci_mat[i*3+2][1] = ecef2eci(2,1); ecef_to_eci_mat[i*3+2][2] = ecef2eci(2,2);

        // std::cout << ecef_to_eci_mat[i*3+0][0] << ", " << ecef_to_eci_mat[i*3+0][1] << ", " << ecef_to_eci_mat[i*3+0][2] << std::endl;
        // std::cout << ecef_to_eci_mat[i*3+1][0] << ", " << ecef_to_eci_mat[i*3+1][1] << ", " << ecef_to_eci_mat[i*3+1][2] << std::endl;
        // std::cout << ecef_to_eci_mat[i*3+2][0] << ", " << ecef_to_eci_mat[i*3+2][1] << ", " << ecef_to_eci_mat[i*3+2][2] << std::endl << std::endl;
        

        eci_to_ecef_mat[i*3+0][0] = ecef2eci(0,0); eci_to_ecef_mat[i*3+0][1] = ecef2eci(1,0); eci_to_ecef_mat[i*3+0][2] = ecef2eci(2,0);
        eci_to_ecef_mat[i*3+1][0] = ecef2eci(0,1); eci_to_ecef_mat[i*3+1][1] = ecef2eci(1,1); eci_to_ecef_mat[i*3+1][2] = ecef2eci(2,1);
        eci_to_ecef_mat[i*3+2][0] = ecef2eci(0,2); eci_to_ecef_mat[i*3+2][1] = ecef2eci(1,2); eci_to_ecef_mat[i*3+2][2] = ecef2eci(2,2);

    }    
std::cout << "-------------------------------------------" << std::endl;
    /*-------------------------------------*/
    /*-------------------------------------*/
    /*-------------------------------------*/


    // Parallelize the loop using TBB
    tbb::parallel_for(tbb::blocked_range<size_t>(0, ode_in.size1()), [&](const tbb::blocked_range<size_t>& range) {
        for (size_t i = range.begin(); i < range.end(); ++i) {

            // Initial conditions
            N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
            sunrealtype *y_data = N_VGetArrayPointer(y);

            y_data[0] = ode_in(i, 0);
            y_data[1] = ode_in(i, 1);
            y_data[2] = ode_in(i, 2);
            y_data[3] = ode_in(i, 3);
            y_data[4] = ode_in(i, 4);
            y_data[5] = ode_in(i, 5);

            // Create CVODE solver
            void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
            if (cvode_mem == nullptr) {
                std::cerr << "Error creating CVODE solver." << std::endl;
                continue;
            }
            if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
                std::cerr << "Error initializing CVODE solver." << std::endl;
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }
            if (CVodeSStolerances(cvode_mem, r_tol, a_tol) != CV_SUCCESS) {
                std::cerr << "Error setting tolerances." << std::endl;
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }

            SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
            SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

            if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
                std::cerr << "Error setting the linear solver." << std::endl;
                SUNLinSolFree(LS);
                SUNMatDestroy(A);
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }

            if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
                std::cerr << "Error setting maximum step size." << std::endl;
                SUNLinSolFree(LS);
                SUNMatDestroy(A);
                CVodeFree(&cvode_mem);
                N_VDestroy(y);
                continue;
            }

            sunrealtype t = t0;
         

            for (size_t i = 0; i < dt_len; i++)
            {
                sunrealtype next_t = t + dt_vector[i];
                int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

                // std::cout << t << ", ---- " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << "jdt: " << jdt << std::endl;

                if (flag < 0) {
                    std::cerr << "Error during integration." << std::endl;
                    break;
                }
            }
            // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << ", " << jdt << std::endl << std::endl;

            output.ode_out(i, 0) = y_data[0];
            output.ode_out(i, 1) = y_data[1];
            output.ode_out(i, 2) = y_data[2];
            output.ode_out(i, 3) = y_data[3];
            output.ode_out(i, 4) = y_data[4];
            output.ode_out(i, 5) = y_data[5];

            // Free resources
            SUNLinSolFree(LS);
            SUNMatDestroy(A);
            N_VDestroy(y);
            CVodeFree(&cvode_mem);
        }
    });

    //  for (size_t i = 0; i < output.ode_out.size1(); i++)
    //         {
    //            std::cout << output.ode_out(i, 0) << ", " << output.ode_out(i, 1) << ", " << output.ode_out(i, 2) << std::endl;
    //         }


    // std::cout << std::endl<< std::endl << std::endl;

    SUNContext_Free(&sunctx);

    return output;
}










// Propagator_param Propagator_sundials_parallel(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt) {
//     Propagator_param output;
//     output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

//     // Problem parameters
//     sunrealtype t0 = ti;                   // Initial time
//     sunrealtype t_f = tf;                  // Final time
//     sunrealtype dt = 1.0;                  // Fixed time step
//     sunrealtype reltol = 1.0e-14;          // Relative tolerance
//     sunrealtype abstol = 1.0e-16;          // Absolute tolerance

//     SUNContext sunctx;
//     if (SUNContext_Create(NULL, &sunctx) != 0) {
//         std::cerr << "Error creating SUNContext." << std::endl;
//         return output;
//     }

//     // Parallelize the loop using TBB
//     tbb::parallel_for(tbb::blocked_range<size_t>(0, ode_in.size1()), [&](const tbb::blocked_range<size_t>& range) {
//         for (size_t i = range.begin(); i < range.end(); ++i) {

//             // Initial conditions
//             N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
//             sunrealtype* y_data = N_VGetArrayPointer(y);

//             y_data[0] = ode_in(i, 0);
//             y_data[1] = ode_in(i, 1);
//             y_data[2] = ode_in(i, 2);
//             y_data[3] = ode_in(i, 3);
//             y_data[4] = ode_in(i, 4);
//             y_data[5] = ode_in(i, 5);

//             // Create CVODE solver
//             void* cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
//             if (cvode_mem == nullptr) {
//                 std::cerr << "Error creating CVODE solver." << std::endl;
//                 continue;
//             }

//             // Initialize CVODE
//             if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
//                 std::cerr << "Error initializing CVODE solver." << std::endl;
//                 CVodeFree(&cvode_mem);
//                 N_VDestroy(y);
//                 continue;
//             }

//             // Set tolerances
//             if (CVodeSStolerances(cvode_mem, reltol, abstol) != CV_SUCCESS) {
//                 std::cerr << "Error setting tolerances." << std::endl;
//                 CVodeFree(&cvode_mem);
//                 N_VDestroy(y);
//                 continue;
//             }

//             // Create the SUNMatrix and SUNLinearSolver
//             SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
//             SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

//             // Attach the matrix and solver to the CVODE solver
//             if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
//                 std::cerr << "Error setting the linear solver." << std::endl;
//                 SUNLinSolFree(LS);
//                 SUNMatDestroy(A);
//                 CVodeFree(&cvode_mem);
//                 N_VDestroy(y);
//                 continue;
//             }

//             // Create the SUNNonlinearSolver
//             SUNNonlinearSolver NLS = SUNNonlinSol_Newton(y, sunctx);
//             if (NLS == NULL || CVodeSetNonlinearSolver(cvode_mem, NLS) != CV_SUCCESS) {
//                 std::cerr << "Error setting the nonlinear solver." << std::endl;
//                 SUNNonlinSolFree(NLS);
//                 SUNLinSolFree(LS);
//                 SUNMatDestroy(A);
//                 CVodeFree(&cvode_mem);
//                 N_VDestroy(y);
//                 continue;
//             }

//             // Force CVODE to take only fixed steps
//             if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
//                 std::cerr << "Error setting maximum step size." << std::endl;
//                 SUNNonlinSolFree(NLS);
//                 SUNLinSolFree(LS);
//                 SUNMatDestroy(A);
//                 CVodeFree(&cvode_mem);
//                 N_VDestroy(y);
//                 continue;
//             }

//             // Time-stepping loop with fixed step size
//             sunrealtype t = t0;
//             while (t < t_f) {
//                 // Integrate up to the next time step
//                 sunrealtype next_t = t + dt;
//                 int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

//                 if (flag < 0) {
//                     std::cerr << "Error during integration." << std::endl;
//                     break;
//                 }
//             }

//             // Store results
//             output.ode_out(i, 0) = y_data[0];
//             output.ode_out(i, 1) = y_data[1];
//             output.ode_out(i, 2) = y_data[2];
//             output.ode_out(i, 3) = y_data[3];
//             output.ode_out(i, 4) = y_data[4];
//             output.ode_out(i, 5) = y_data[5];

//             // Free resources
//             SUNNonlinSolFree(NLS);
//             SUNLinSolFree(LS);
//             SUNMatDestroy(A);
//             N_VDestroy(y);
//             CVodeFree(&cvode_mem);
//         }
//     });

//     SUNContext_Free(&sunctx);

//     return output;
// }