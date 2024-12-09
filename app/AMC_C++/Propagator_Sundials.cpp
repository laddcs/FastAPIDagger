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
#include <sundials/sundials_core.hpp>

#include <sunnonlinsol/sunnonlinsol_newton.h>  // Nonlinear solver: Newton
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>  // Nonlinear solver: Fixed-point

#include "Astro_Functions.h"
#include "Propagator.h"
#include "Perturbations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/matrix_proxy.hpp>
#include <mutex>

// Define a global mutex for protecting access to output.re_entry_points
std::mutex re_entry_mutex;

using namespace boost::numeric::ublas;

const std::string tle_filename = "input_tle.txt";
double BC = get_Bstar_from_TLE(tle_filename);

// Define realtype for consistency with SUNDIALS
typedef double sunrealtype;

struct UserData {
    // int i;  // The full matrix
    sunrealtype  dt_vec;
    std::vector<double> full_dt_vector;
    ublas::matrix<double> current_ecef_to_eci;
    ublas::matrix<double> current_eci_to_ecef;
    ublas::matrix<double> current_PM;
    ublas::matrix<double> current_P_N_S;

};

struct UsrData {
    // int i;  // The full matrix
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

    // std::cout << " --------------ODE_single---------------------- " << std::endl; 
    // std::cout << ecef_eci(0,0) << ", " << ecef_eci(0,1) << ", " << ecef_eci(0,2) << std::endl;
    // std::cout << ecef_eci(1,0) << ", " << ecef_eci(1,1) << ", " << ecef_eci(1,2) << std::endl;
    // std::cout << ecef_eci(2,0) << ", " << ecef_eci(2,1) << ", " << ecef_eci(2,2) << std::endl << std::endl;
    // std::cout << " --------------------------------------------- " << std::endl; 


    // std::cout << " -----ODE_single---- " << nnx << std::endl; 

    sunrealtype *y_data = N_VGetArrayPointer(y);
    sunrealtype *ydot_data = N_VGetArrayPointer(ydot);


    ublas:vector<double> pos_eci(3);
    pos_eci(0) = y_data[0];
    pos_eci(1) = y_data[1];
    pos_eci(2) = y_data[2];
    vector<double> pos_ecef = prod(eci_ecef, pos_eci);

    // double BC = 0.0;
    ublas::vector<double> perturbing_accelerations = Perturbations(pos_ecef[0], pos_ecef[1], pos_ecef[2], y_data[3], y_data[4], y_data[5], BC);
    vector<double> perturb_accn = prod(ecef_eci, perturbing_accelerations);

    // std::cout << "perturb_accn: " << perturb_accn << "\n";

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

    // UserData *data = static_cast<UserData*>(user_data);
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



    // double BC = 0.0;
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

    std::vector<std::vector<double>> generate2DArray;
    // std::vector<std::vector<double>> re_entry_points;
    // output.ublas::matrix<double> re_entry_points(0,3);
    output.re_entry_points = ublas::zero_matrix<double>(0,3);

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
            // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;

            ublas::vector<double> poseci(3);
            poseci(0) = y_data[0];
            poseci(1) = y_data[1];
            poseci(2) = y_data[2];
            vector<double> posecef = prod(ublas::subrange(eci_to_ecef_mat, (step_count-1) * 3, (step_count-1) * 3 + 3, 0, 3), poseci);
            double posecef_radd = std::pow((std::pow(posecef(0), 2) + std::pow(posecef(1), 2) + std::pow(posecef(2), 2)), 0.5);
            // if (abs(posecef_radd - 6378) < 55 && abs(posecef_radd - 6378) > 2){
            //     std::cout << " -----------posecef_radd----------- " << posecef_radd - 6378 << std::endl; 
            // }
            double radd = 1/6378.0;
            std::vector<double> rr1{posecef(0)*radd, posecef(1)*radd, posecef(2)*radd};
            output.generate2DArray.push_back(rr1);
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
            // std::cout << t << ", " << y_data[0] << ", " << y_data[1] << ", " << y_data[2] << std::endl;
           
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

    // std::cout << "P_N_S_mat_rows: " << P_N_S_mat.size1() << "\n";
    // std::cout << "P_N_S_mat_cols: " << P_N_S_mat.size2() << "\n";
    // std::cout << "ecef_to_eci_mat_rows: " << P_N_S_mat.size1() << "\n";
    // std::cout << "ecef_to_eci_mat_cols: " << P_N_S_mat.size2() << "\n";
    // std::cout << "eci_to_ecef_mat_rows: " << P_N_S_mat.size1() << "\n";
    // std::cout << "eci_to_ecef_mat_cols: " << P_N_S_mat.size2() << "\n";
    // std::cout << "pm_matrix_mat_rows: " << P_N_S_mat.size1() << "\n";
    // std::cout << "pm_matrix_mat_cols: " << P_N_S_mat.size2() << "\n";

    SUNLinSolFree(LS);
    SUNMatDestroy(A);
    N_VDestroy(y);
    CVodeFree(&cvode_mem);
    delete dat;

// std::cout << " ---- ssssssssssslkanfkaskdldskllslkasl;fkdsflkvskjdmfv ------------ " << std::endl;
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
         
            // std::cout << " ---- *******************************************************************-----;fkdsflkvskjdmfv ------------ " << std::endl;
            for (size_t j = 0; j < dt_len; j++)
            {
                data->dtc = dt_vector[j];

                data->current_eci_to_ecef = ublas::subrange(eci_to_ecef_mat, j * 3, j * 3 + 3, 0, 3);
                data->current_ecef_to_eci = ublas::subrange(ecef_to_eci_mat, j * 3, j * 3 + 3, 0, 3);
                data->current_PM = ublas::subrange(P_N_S_mat, j * 3, j * 3 + 3, 0, 3);
                data->current_P_N_S = ublas::subrange(pm_matrix_mat, j * 3, j * 3 + 3, 0, 3);
                

                sunrealtype next_t = t + dt_vector[j];
                int flag = CVode(cvode_mem, next_t, y, &t, CV_NORMAL); // Step to the next fixed time point

                // if (t < tf){
                //     ublas::vector<double> poseci(3);
                //     poseci(0) = y_data[0];
                //     poseci(1) = y_data[1];
                //     poseci(2) = y_data[2];
                //     vector<double> posecef = prod(ublas::subrange(eci_to_ecef_mat, j * 3, j * 3 + 3, 0, 3), poseci);

                //     double posecef_radd = std::pow((std::pow(posecef(0), 2) + std::pow(posecef(1), 2) + std::pow(posecef(2), 2)), 0.5) - 6378.0;

                //     if (posecef_radd < 1.0) {
                //         output.re_entry_points.resize(output.re_entry_points.size1() + 1, 4, true); 
                //         std::cout << i <<  "     ---- re_entry_points SIZE ----------- " << output.re_entry_points.size1() << std::endl;

                //         output.re_entry_points(output.re_entry_points.size1() - 1, 0) = t; 
                //         output.re_entry_points(output.re_entry_points.size1() - 1, 1) = posecef(0); 
                //         output.re_entry_points(output.re_entry_points.size1() - 1, 2) = posecef(1); 
                //         output.re_entry_points(output.re_entry_points.size1() - 1, 3) = posecef(2); 

                //         // std::cout << t << ", ---- " << posecef(0) << ", " << posecef(1) << ", " << posecef(2) << std::endl;

                //         break;
                //     }
                // }

                if (t < tf) {
                    ublas::vector<double> poseci(3);
                    poseci(0) = y_data[0];
                    poseci(1) = y_data[1];
                    poseci(2) = y_data[2];
                    vector<double> posecef = prod(ublas::subrange(eci_to_ecef_mat, j * 3, j * 3 + 3, 0, 3), poseci);

                    double posecef_radd = std::sqrt(std::pow(posecef(0), 2) + std::pow(posecef(1), 2) + std::pow(posecef(2), 2)) - 6378.0;

                    if (posecef_radd < 1.0) {
                        {
                            // Lock the mutex to ensure only one thread accesses re_entry_points at a time
                            std::lock_guard<std::mutex> guard(re_entry_mutex);

                            // Safely resize and modify the re_entry_points matrix
                            output.re_entry_points.resize(output.re_entry_points.size1() + 1, 4, true);
                            // std::cout << i << " ---- re_entry_points SIZE ----------- " << output.re_entry_points.size1() << std::endl;

                            output.re_entry_points(output.re_entry_points.size1() - 1, 0) = t;
                            output.re_entry_points(output.re_entry_points.size1() - 1, 1) = posecef(0);
                            output.re_entry_points(output.re_entry_points.size1() - 1, 2) = posecef(1);
                            output.re_entry_points(output.re_entry_points.size1() - 1, 3) = posecef(2);
                        }
                        // Exit the loop once the re-entry point has been recorded
                        break;
                    }
            }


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


    // std::cout << " --------------------------------------------   outside   ----------------------------------------------------- " << std::endl;

    // std::cout << " ---- re_entry_points.size1() ------------ " << output.re_entry_points.size1() << std::endl;

    // int min_value = std::numeric_limits<int>::max();  // Largest possible integer
//     int max_value = std::numeric_limits<int>::min();  // Smallest possible integer

    // for (size_t i = 0; i < re_entry_points.size(); ++i) {

    //     // std::cout << "i: " << i  << ",  " << re_entry_points[i][0] << ",  " << re_entry_points[i][1] << ", " << re_entry_points[i][2] << ", " << re_entry_points[i][3] << std::endl;
    //     if (re_entry_points[i][0] < min_value) {
    //         min_value = re_entry_points[i][0];  // Update min_value if a smaller value is found
    //     }
    //     if (re_entry_points[i][0] > max_value) {
    //         max_value = re_entry_points[i][0];  // Update max_value if a larger value is found
    //     }
    // }

    // if (re_entry_points.size() > ode_in.size1()*0.5){
    //     output.re_entry_impact = true;
    //     // std::cout << "Minimum value: " << min_value << std::endl;
    //     // std::cout << "Maximum value: " << max_value << std::endl;

    //     std::cout << "rows: " << re_entry_points.size() << "\n";
    // }
    // else{
    //     output.re_entry_impact = false;
    // }


    SUNContext_Free(&sunctx);

    return output;
}

