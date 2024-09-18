#include <iostream>
#include <cmath>
#include <chrono>
#include <cvode/cvode.h>                 
#include <nvector/nvector_serial.h>       
#include <sunmatrix/sunmatrix_dense.h>   
#include <sunlinsol/sunlinsol_dense.h>    
#include <sundials/sundials_types.h>     
#include <sundials/sundials_math.h>      
#include <tbb/tbb.h>                     
#include <sundials/sundials_core.hpp>

#include <sunnonlinsol/sunnonlinsol_newton.h> 
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>

#include "Astro_Functions.h"
#include "Propagator.h"
#include "Perturbations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/matrix_proxy.hpp>


using namespace boost::numeric::ublas;

typedef double sunrealtype;

struct UserData {
    sunrealtype  dt_vec;
    std::vector<double> full_dt_vector;
    ublas::matrix<double> current_ecef_to_eci;
    ublas::matrix<double> current_eci_to_ecef;
    ublas::matrix<double> current_PM;
    ublas::matrix<double> current_P_N_S;

};

struct UsrData {
    sunrealtype  dtc;
    ublas::matrix<double> current_ecef_to_eci;
    ublas::matrix<double> current_eci_to_ecef;
    ublas::matrix<double> current_PM;
    ublas::matrix<double> current_P_N_S;
};

int ODE_single(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data) {

    UsrData *dat = static_cast<UsrData*>(user_data);
    auto nnx = dat->dtc;

    auto ecef_eci = dat->current_ecef_to_eci;
    auto eci_ecef = dat->current_eci_to_ecef;
    auto PM = dat->current_PM;
    auto PNS = dat->current_P_N_S;

    sunrealtype *y_data = N_VGetArrayPointer(y);
    sunrealtype *ydot_data = N_VGetArrayPointer(ydot);


    ublas:vector<double> pos_eci(3);
    pos_eci(0) = y_data[0];
    pos_eci(1) = y_data[1];
    pos_eci(2) = y_data[2];
    vector<double> pos_ecef = prod(eci_ecef, pos_eci);

    double BC = 0.0;
    ublas::vector<double> perturbing_accelerations = Perturbations(pos_ecef[0], pos_ecef[1], pos_ecef[2], y_data[3], y_data[4], y_data[5], BC);
    vector<double> perturb_accn = prod(ecef_eci, perturbing_accelerations);

    const double mue = 3.986004418e5;
    ydot_data[0] = y_data[3];
    ydot_data[1] = y_data[4];
    ydot_data[2] = y_data[5];

    double radn = std::pow((std::pow(y_data[0], 2) + std::pow(y_data[1], 2) + std::pow(y_data[2], 2)), 1.5);
    ydot_data[3] = ((-mue * y_data[0]) / radn) + perturb_accn(0);
    ydot_data[4] = ((-mue * y_data[1]) / radn) + perturb_accn(1);
    ydot_data[5] = ((-mue * y_data[2]) / radn) + perturb_accn(2);

    return 0;
}
// 
int rhs_function(sunrealtype t, N_Vector y, N_Vector ydot, void* user_data) {

    UsrData *data = static_cast<UsrData*>(user_data);

    auto nnx = data->dtc;

    auto ecef_eci = data->current_ecef_to_eci;
    auto eci_ecef = data->current_eci_to_ecef;
    auto PM = data->current_PM;
    auto PNS = data->current_P_N_S;

    sunrealtype *y_data = N_VGetArrayPointer(y);
    sunrealtype *ydot_data = N_VGetArrayPointer(ydot);


    ublas:vector<double> pos_eci(3);
    pos_eci(0) = y_data[0];
    pos_eci(1) = y_data[1];
    pos_eci(2) = y_data[2];
    vector<double> pos_ecef = prod(eci_ecef, pos_eci);

    double BC = 0.0;
    ublas::vector<double> perturbing_accelerations = Perturbations(pos_ecef[0], pos_ecef[1], pos_ecef[2], y_data[3], y_data[4], y_data[5], BC);
    vector<double> perturb_accn = prod(ecef_eci, perturbing_accelerations);

    const double mue = 3.986004418e5;
    ydot_data[0] = y_data[3];
    ydot_data[1] = y_data[4];
    ydot_data[2] = y_data[5];

    double radn = std::pow((std::pow(y_data[0], 2) + std::pow(y_data[1], 2) + std::pow(y_data[2], 2)), 1.5);
    ydot_data[3] = ((-mue * y_data[0]) / radn) + perturb_accn(0);
    ydot_data[4] = ((-mue * y_data[1]) / radn) + perturb_accn(1);
    ydot_data[5] = ((-mue * y_data[2]) / radn) + perturb_accn(2);

    return 0;
}

// int main() {

// Propagator_param Propagator_sundials(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt)
// {

//     // std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

//     Propagator_param output;

//     output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

//     // Problem parameters
//     sunrealtype t0 = ti;                   // Initial time
//     sunrealtype t_f = tf;               // Final time
//     sunrealtype dt = 5.0;                   // Fixed time step
//     sunrealtype reltol = 1.0e-14;           // Relative tolerance
//     sunrealtype abstol = 1.0e-16;           // Absolute tolerance

//     SUNContext sunctx;
//     if (SUNContext_Create(NULL, &sunctx) != 0) {
//         std::cerr << "Error creating SUNContext." << std::endl;
//         // return -1;
//     }

//     for (int i = 0; i < ode_in.size1(); ++i) {

//         // Initial conditions
//         N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
//         sunrealtype *y_data = N_VGetArrayPointer(y);

//         y_data[0] = ode_in(i, 0);
//         y_data[1] = ode_in(i, 1);
//         y_data[2] = ode_in(i, 2);
//         y_data[3] = ode_in(i, 3);
//         y_data[4] = ode_in(i, 4);
//         y_data[5] = ode_in(i, 5);



//         // Create CVODE solver
//         void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
//         if (cvode_mem == nullptr) {
//             std::cerr << "Error creating CVODE solver." << std::endl;
//             // return -1;
//         }

//         // Initialize CVODE
//         if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
//             std::cerr << "Error initializing CVODE solver." << std::endl;
//             // return -1;
//         }

//         // Set tolerances
//         if (CVodeSStolerances(cvode_mem, reltol, abstol) != CV_SUCCESS) {
//             std::cerr << "Error setting tolerances." << std::endl;
//             // return -1;
//         }

//         // Create the SUNMatrix and SUNLinearSolver
//         SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
//         SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

//         // Attach the matrix and solver to the CVODE solver
//         if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
//             std::cerr << "Error setting the linear solver." << std::endl;
//             // return -1;
//         }

//         // Force CVODE to take only fixed steps
//         if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
//             std::cerr << "Error setting maximum step size." << std::endl;
//             // return -1;
//         }

//         // Time-stepping loop with fixed step size
//         sunrealtype t = t0;
//         while (t < t_f) {
//             // Integrate up to the next time step
//             sunrealtype next_t = t + dt;
//             int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

//             if (flag < 0) {
//                 std::cerr << "Error during integration." << std::endl;
//                 break;
//             }

//             // Print the current time and state
//             // std::cout << "Time: " << t << ", State: ["
//             //           << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << "]" << std::endl;

//             // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
//         }

//         // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;

//         output.ode_out(i,0) = y_data[0];
//         output.ode_out(i,1) = y_data[1];
//         output.ode_out(i,2) = y_data[2];

//         output.ode_out(i,3) = y_data[3];
//         output.ode_out(i,4) = y_data[4];
//         output.ode_out(i,5) = y_data[5];

//         // std::cout << t << " ----- " << output.ode_out(i,0) << ", " << output.ode_out(i,1) << ", " << output.ode_out(i,2) << std::endl;

//         // Free resources
//         SUNLinSolFree(LS);
//         SUNMatDestroy(A);
//         N_VDestroy(y);
//         CVodeFree(&cvode_mem);

//     }

//     // std::cout << " -----oooo---- \n"; 
//     return output;

// }









// Propagator_param Propagator_sundials_parallel(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int,double jdt)
// {
//     Propagator_param output;
//     output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

//     // std::cout << "-----------------:Here-----------------: " << '\n';

//     // Problem parameters
//     sunrealtype t0 = ti;                   // Initial time
//     sunrealtype t_f = tf;                  // Final time
//     sunrealtype dt = 1.0;                  // Fixed time step
//     sunrealtype reltol = 1.0e-14;          // Relative tolerance
//     sunrealtype abstol = 1.0e-16;          // Absolute tolerance

//     SUNContext sunctx;
//     if (SUNContext_Create(NULL, &sunctx) != 0) {
//         std::cerr << "Error creating SUNContext." << std::endl;
//         // return output;
//     }

//      sunrealtype t_JD = ti;
//     // sunrealtype 

//     // std::cout << "t_JD: " << t_JD << std::endl;
//     // std::cout << "t_f: " << t_f << std::endl;
//     while (t_JD < t_f) {
//         t_JD = t_JD + dt;
//         jdt = jdt + 0.0000115740112960338592529296875;
//         // int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

//         // if (flag < 0) {
//         //     std::cerr << "Error during integration." << std::endl;
//         //     break;
//         // }
//         // std::cout << "jdt---: " << jdt << "      t_JD---: " << t_JD << std::endl;
//     }


    


//     // Parallelize the loop using TBB
//     tbb::parallel_for(tbb::blocked_range<size_t>(0, ode_in.size1()), [&](const tbb::blocked_range<size_t>& range) {
//         for (size_t i = range.begin(); i < range.end(); ++i) {

//             // Initial conditions
//             N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
//             sunrealtype *y_data = N_VGetArrayPointer(y);

//             y_data[0] = ode_in(i, 0);
//             y_data[1] = ode_in(i, 1);
//             y_data[2] = ode_in(i, 2);
//             y_data[3] = ode_in(i, 3);
//             y_data[4] = ode_in(i, 4);
//             y_data[5] = ode_in(i, 5);

//             // Create CVODE solver
//             void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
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
// //             std::cout << "Current relative tolerance: " << reltol << std::endl;
// // std::cout << "Current absolute tolerance: " << abstol << std::endl;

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

//             // Force CVODE to take only fixed steps
//             if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
//                 std::cerr << "Error setting maximum step size." << std::endl;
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

//             output.ode_out(i, 0) = y_data[0];
//             output.ode_out(i, 1) = y_data[1];
//             output.ode_out(i, 2) = y_data[2];
//             output.ode_out(i, 3) = y_data[3];
//             output.ode_out(i, 4) = y_data[4];
//             output.ode_out(i, 5) = y_data[5];

//             // Free resources
//             SUNLinSolFree(LS);
//             SUNMatDestroy(A);
//             N_VDestroy(y);
//             CVodeFree(&cvode_mem);
//         }
//     });


//     /*-------------------------------------*/
//     /*-------------------------------------*/
//     /*-------------------------------------*/
    

//         N_Vector y = N_VNew_Serial(6, sunctx);       // Create a serial vector with 6 elements
//         sunrealtype *y_data = N_VGetArrayPointer(y);

//         y_data[0] = ode_in(rand_int, 0);
//         y_data[1] = ode_in(rand_int, 1);
//         y_data[2] = ode_in(rand_int, 2);
//         y_data[3] = ode_in(rand_int, 3);
//         y_data[4] = ode_in(rand_int, 4);
//         y_data[5] = ode_in(rand_int, 5);

//         void *cvode_mem = CVodeCreate(CV_BDF, sunctx);  // Using BDF method
//         if (cvode_mem == nullptr) {
//             std::cerr << "Error creating CVODE solver." << std::endl;
//             // return -1;
//         }

//         if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
//             std::cerr << "Error initializing CVODE solver." << std::endl;
//             // return -1;
//         }

//         if (CVodeSStolerances(cvode_mem, reltol, abstol) != CV_SUCCESS) { 
//             std::cerr << "Error setting tolerances." << std::endl;
//             // return -1;
//         }

//         SUNMatrix A = SUNDenseMatrix(6, 6, sunctx);          // Create a 6x6 dense matrix
//         SUNLinearSolver LS = SUNLinSol_Dense(y, A, sunctx);  // Create a dense linear solver

//         if (CVodeSetLinearSolver(cvode_mem, LS, A) != CV_SUCCESS) {
//             std::cerr << "Error setting the linear solver." << std::endl;
//             // return -1;
//         }

//         if (CVodeSetMaxStep(cvode_mem, dt) != CV_SUCCESS) {
//             std::cerr << "Error setting maximum step size." << std::endl;
//             // return -1;
//         }

//         sunrealtype t = t0;
//         while (t < t_f) {
//             sunrealtype next_t = t + dt;
//             jdt = jdt + 0.0000115740112960338592529296875;
//             int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

//             if (flag < 0) {
//                 std::cerr << "Error during integration." << std::endl;
//                 break;
//             }
//             // std::cout << "jdt: " << jdt << std::endl;
//             // std::cout << t << ", ---- " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << "jdt: " << jdt << std::endl;
//             // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << ", " << y_data[3] << ", " << y_data[4] << ", " << y_data[5] << std::endl;
//         }


//     /*-------------------------------------*/
//     /*-------------------------------------*/
//     /*-------------------------------------*/

//     SUNContext_Free(&sunctx);

//     return output;
// }

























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

    /*----------------------------------------------------------------------------------*/
    /*--------------------------- Single_particle_propogator ---------------------------*/
    /*----------------------------------------------------------------------------------*/
    UsrData *dat = new UsrData;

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
    CVodeSetUserData(cvode_mem, dat);

    if (CVodeInit(cvode_mem, ODE_single, t0, y) != CV_SUCCESS) {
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
    std::vector<double> dt_vector;

    double storeT = t0;
    double d_t = 0;
    sunrealtype tJD = ti;

    int mat_size = 3;
    ublas::matrix<double> P_N_S_mat(3,3);
    ublas::matrix<double> ecef_to_eci_mat(3,3);
    ublas::matrix<double> eci_to_ecef_mat(3,3);
    ublas::matrix<double> pm_matrix_mat(3,3);



    while (t < tf) {
        auto [P_N_S, ecef2eci, pm_matrix] = COORDINATESYSTEM::ecef_to_eci(iau80arr, e80, TT[step_count], ddpsi, ddeps, JD_vector[step_count], lod, xp, yp);

        P_N_S_mat(step_count*3+0,0) = P_N_S(0,0); P_N_S_mat(step_count*3+0,1) = P_N_S(0,1); P_N_S_mat(step_count*3+0,2) = P_N_S(0,2);
        P_N_S_mat(step_count*3+1,0) = P_N_S(1,0); P_N_S_mat(step_count*3+1,1) = P_N_S(1,1); P_N_S_mat(step_count*3+1,2) = P_N_S(1,2);
        P_N_S_mat(step_count*3+2,0) = P_N_S(2,0); P_N_S_mat(step_count*3+2,1) = P_N_S(2,1); P_N_S_mat(step_count*3+2,2) = P_N_S(2,2);

        ecef_to_eci_mat(step_count*3+0,0) = ecef2eci(0,0); ecef_to_eci_mat(step_count*3+0,1) = ecef2eci(0,1); ecef_to_eci_mat(step_count*3+0,2) = ecef2eci(0,2);
        ecef_to_eci_mat(step_count*3+1,0) = ecef2eci(1,0); ecef_to_eci_mat(step_count*3+1,1) = ecef2eci(1,1); ecef_to_eci_mat(step_count*3+1,2) = ecef2eci(1,2);
        ecef_to_eci_mat(step_count*3+2,0) = ecef2eci(2,0); ecef_to_eci_mat(step_count*3+2,1) = ecef2eci(2,1); ecef_to_eci_mat(step_count*3+2,2) = ecef2eci(2,2);
        
        eci_to_ecef_mat(step_count*3+0,0) = ecef2eci(0,0); eci_to_ecef_mat(step_count*3+0,1) = ecef2eci(1,0); eci_to_ecef_mat(step_count*3+0,2) = ecef2eci(2,0);
        eci_to_ecef_mat(step_count*3+1,0) = ecef2eci(0,1); eci_to_ecef_mat(step_count*3+1,1) = ecef2eci(1,1); eci_to_ecef_mat(step_count*3+1,2) = ecef2eci(2,1);
        eci_to_ecef_mat(step_count*3+2,0) = ecef2eci(0,2); eci_to_ecef_mat(step_count*3+2,1) = ecef2eci(1,2); eci_to_ecef_mat(step_count*3+2,2) = ecef2eci(2,2);

        pm_matrix_mat(step_count*3+0,0) = pm_matrix(0,0); pm_matrix_mat(step_count*3+0,1) = pm_matrix(0,1); pm_matrix_mat(step_count*3+0,2) = pm_matrix(0,2);
        pm_matrix_mat(step_count*3+1,0) = pm_matrix(1,0); pm_matrix_mat(step_count*3+1,1) = pm_matrix(1,1); pm_matrix_mat(step_count*3+1,2) = pm_matrix(1,2);
        pm_matrix_mat(step_count*3+2,0) = pm_matrix(2,0); pm_matrix_mat(step_count*3+2,1) = pm_matrix(2,1); pm_matrix_mat(step_count*3+2,2) = pm_matrix(2,2);

        dat->current_eci_to_ecef = ublas::subrange(eci_to_ecef_mat, step_count * 3, step_count * 3 + 3, 0, 3);
        dat->current_ecef_to_eci = ublas::subrange(ecef_to_eci_mat, step_count * 3, step_count * 3 + 3, 0, 3);
        dat->current_PM = ublas::subrange(P_N_S_mat, step_count * 3, step_count * 3 + 3, 0, 3);
        dat->current_P_N_S = ublas::subrange(pm_matrix_mat, step_count * 3, step_count * 3 + 3, 0, 3);

        step_count++;
        dat->dtc = step_count;
        
        sunrealtype next_t = std::min(t + 1.0, tf); // Adjust step to not overshoot tf

        int flag = CVode(cvode_mem, next_t, y, &t, CV_ONE_STEP); // Step one step at a time
        if (t < tf){
            std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
        }

        if (flag < 0) {
            std::cerr << "Error during integration." << std::endl;
            break;
        }
        if (t >= tf) {
            t = tf; 
           
            CVodeGetDky(cvode_mem, tf, 0, y); // Update state at the exact tf


            d_t = tf-storeT;
            dt_vector.push_back(d_t);
            jdt = jdt + d_t*0.0000115740112960338592529296875;
            JD_vector.push_back(jdt);
            TT.push_back((jdt - 2451545.0)/36525);
            // std::cout << "y_data: " << t << ",-- " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
            std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
           
            break;
        }

        std::size_t new_size = mat_size + 3;

        // Resize the matrix to new_size x new_size
        ecef_to_eci_mat.resize(new_size, 3, true); 
        eci_to_ecef_mat.resize(new_size, 3, true);
        pm_matrix_mat.resize(new_size, 3, true); 
        P_N_S_mat.resize(new_size, 3, true); 

        mat_size = new_size;
   
        d_t = t-storeT;
        dt_vector.push_back(d_t);
        jdt = jdt + d_t*0.0000115740112960338592529296875;
        JD_vector.push_back(jdt);
        TT.push_back((jdt - 2451545.0)/36525);
        storeT = t;        
    }
    SUNLinSolFree(LS);
    SUNMatDestroy(A);
    N_VDestroy(y);
    CVodeFree(&cvode_mem);
    delete dat;


    /*-------------------------------------*/
    /*-------------------------------------*/
    /*-------------------------------------*/

    int dt_len = dt_vector.size();
    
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

     
            UsrData *data = new UsrData;
            CVodeSetUserData(cvode_mem, data);

            if (CVodeInit(cvode_mem, rhs_function, t0, y) != CV_SUCCESS) {
            // if (CVodeInit(cvode_mem, ODE_single, t0, y) != CV_SUCCESS) {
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
         

            for (size_t j = 0; j < dt_len; j++)
            {
                data->dtc = dt_vector[j];

                data->current_eci_to_ecef = ublas::subrange(eci_to_ecef_mat, j * 3, j * 3 + 3, 0, 3);
                data->current_ecef_to_eci = ublas::subrange(ecef_to_eci_mat, j * 3, j * 3 + 3, 0, 3);
                data->current_PM = ublas::subrange(P_N_S_mat, j * 3, j * 3 + 3, 0, 3);
                data->current_P_N_S = ublas::subrange(pm_matrix_mat, j * 3, j * 3 + 3, 0, 3);
                

                sunrealtype next_t = t + dt_vector[j];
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
            delete data;
            SUNLinSolFree(LS);
            SUNMatDestroy(A);
            N_VDestroy(y);
            CVodeFree(&cvode_mem);
        }
    });

    SUNContext_Free(&sunctx);

    return output;
}

