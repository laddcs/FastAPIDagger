// // #include <iostream>
// // #include <vector>
// // #include <cmath>

// // #include <boost/numeric/odeint.hpp>
// // #include <boost/numeric/ublas/matrix.hpp>
// // #include <tbb/parallel_for.h>
// // #include <tbb/blocked_range.h>
// // #include <mutex>
// // #include "Propagator.h"
// // #include "Perturbations.h"

// // #include "Astro_Functions.h"
// // #include "Perturbations.h"

// // #include "MatrixOperations.h"
// // #include "Astro_Coordinate_Conversion.h"
// // #include "MatrixOperations.h"
// // #include "SGP4.h"


// // using namespace std;
// // using namespace boost::numeric::odeint;
// // using namespace boost::numeric::ublas;
// // using namespace tbb;

// // typedef std::vector<double> state_type;

// // // Define the harmonic oscillator ODE system
// // // void Orbital_Motion(const state_type &x, state_type &dxdt, double t, double jdt) {
// // //     double mue = 3.986004418e5; 

// // //     ublas::vector<double> perturbing_accelerations = Perturbations(x[0], x[1], x[2], x[3], x[4], x[5], jdt, BC);


// // //     dxdt[0] = x[3];
// // //     dxdt[1] = x[4];
// // //     dxdt[2] = x[5];
// // //     dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// // //     dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// // //     dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// // // }

// // // class Orbital_Motion {

// // //     double mue;
// // //     double jdt;

// // // public:
// // //     Orbital_Motion( double gam ,double jdt ) : mue(gam), jdt(jdt) { }

// // //     void operator() ( const state_type &x , state_type &dxdt , const double /* t */ )
// // //     {
// // //         double BC = 0.0;
// // //         double jdt = 0.0;

// // //         double rx = x[0]; 
// // //         double ry = x[1]; 
// // //         double rz = x[2];
// // //         double vx = x[3];
// // //         double vy = x[4];
// // //         double vz = x[5];
// // //         // ublas::vector<double> perturbing_accelerations = Perturbations(rx, ry, rz, vx, vy, vz, jdt, BC);
// // //         dxdt[0] = x[3];
// // //         dxdt[1] = x[4];
// // //         dxdt[2] = x[5];
// // //         // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(0);
// // //         // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(1);
// // //         // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(2);
// // //         // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// // //         // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// // //         // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));


// // //         double Re = 6378.14;
// // //         double J2 = 0.001082;  // J2 value

// // //         ublas::vector<double> radn(3);
// // //         radn(0) = x[0];
// // //         radn(1) = x[1];
// // //         radn(2) = x[2];

// // //         // J2 perturbation acceleration
// // //         double rad = norm_2(radn);
// // //         double den = pow( rad, 3 );
// // //         double aJ2_factor = -1.5 * J2 * (mue / std::pow(rad, 2)) * std::pow(Re / rad, 2);
// // //         double aJ2_common = (1 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2));

// // //         dxdt[3] = ((-mue * x[0]) / den) + aJ2_factor * aJ2_common * radn(0) / rad;
// // //         dxdt[4] = ((-mue * x[1]) / den) + aJ2_factor * aJ2_common * radn(1) / rad;
// // //         dxdt[5] = ((-mue * x[2]) / den) + aJ2_factor * (3 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2)) * radn(2) / rad;

// // //     }
// // // };



// // class Orbital_Motion {

// //     double mue;
// //     double jdt;

// // public:
// //     Orbital_Motion( double gam ,double jdt ) : mue(gam), jdt(jdt) { }

// //     void operator() ( const state_type &x , state_type &dxdt , const double /* t */ )
// //     {
// //         double BC = 0.0;
// //         double jdt = 0.0;

// //         double rx = x[0]; 
// //         double ry = x[1]; 
// //         double rz = x[2];
// //         double vx = x[3];
// //         double vy = x[4];
// //         double vz = x[5];
// //         dxdt[0] = x[3];
// //         dxdt[1] = x[4];
// //         dxdt[2] = x[5];


// //         //---------------------

// //         double ttt = (2460537 - 2451545.0) / 36525.0;

// //         // Example values for lod, xp, yp, eqeterms, ddpsi, ddeps
// //         double lod = -0.0008267;  // Example value
// //         double xp = 5.959620656e-07;  // Example value
// //         double yp = 2.322330255e-06;  // Example value
// //         int eqeterms = 2;  // Example value


// //         // std::cout << "yp:" << 2.322330255e-06 << std::endl;

// //         double conv = M_PI / (180.0 * 3600.0);
// //         double ddpsi = -0.052195 * conv;  // Example value
// //         double ddeps = -0.003875 * conv;  // Example value

// //         // Transform from ECI to ECEF

// //         double reci[3], veci[3], aeci[3];
// //         double recef[3], vecef[3], aecef[3];
// //         reci[0] = x[0];
// //         reci[1] = x[1];
// //         reci[2] = x[2];
// //         veci[0] = x[3];
// //         veci[1] = x[4];
// //         veci[2] = x[5];
// //         aeci[0] = 0;
// //         aeci[1] = 0;
// //         aeci[2] = 0;

// //         iau80data iau80arr;
// //         eOpt opt;
// //         ASTROFUNCTIONS::iau80in(iau80arr);
// //         opt = e80;

// //         COORDINATESYSTEM::eci_2_ecef(reci, veci, aeci, recef, vecef, aecef, iau80arr, e80, ttt, ddpsi, ddeps, 2460537, lod, xp, yp);
  
// //         ublas::vector<double> r_ecef(3);
// //         r_ecef(0) = reci[0];
// //         r_ecef(1) = reci[1];
// //         r_ecef(2) = reci[2];
// //         ublas::vector<double> v_ecef(3);  
// //         v_ecef(0) = veci[0];
// //         v_ecef(1) = veci[1];
// //         v_ecef(2) = veci[2];
// //         //---------------------


// //         double Re = 6378.14;
// //         double J2 = 0.001082;  // J2 value

// //         ublas::vector<double> radn(3);
// //         radn(0) = x[0];
// //         radn(1) = x[1];
// //         radn(2) = x[2];

// //         // J2 perturbation acceleration
// //         double rad = norm_2(r_ecef);
// //         double rad_eci = norm_2(radn);
// //         double den = pow( rad, 3 );
// //         double aJ2_factor = -1.5 * J2 * (mue / std::pow(rad, 2)) * std::pow(Re / rad, 2);
// //         double aJ2_common = (1 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2));

// //         dxdt[3] = ((-mue * x[0]) / den) + aJ2_factor * aJ2_common * radn(0) / rad;
// //         dxdt[4] = ((-mue * x[1]) / den) + aJ2_factor * aJ2_common * radn(1) / rad;
// //         dxdt[5] = ((-mue * x[2]) / den) + aJ2_factor * (3 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2)) * radn(2) / rad;

// //     }
// // };








// // // Event detection function to check if position crosses zero
// // bool zero_crossing_event(const state_type &x) {
// //     // return (x[0] * x[1] < 0.0);
// //     return x[0] >= 0.5*100000000;
// // }

// // // Observer function to detect events and ensure strict final time
// // struct observer {
// //     double t_end;
// //     double last_event_time;
// //     double tolerance;
// //     bool strict_final_time;

// //     observer(double t_end_, double tolerance_, bool strict_final_time_)
// //         : t_end(t_end_), last_event_time(-1), tolerance(tolerance_), strict_final_time(strict_final_time_) {}

// //     void operator()(const state_type &x, double t) {
// //         if (zero_crossing_event(x) && (t - last_event_time > tolerance)) {
// //             std::cout << "Event detected at time t = " << t 
// //                       << ", position = " << x[0] 
// //                       << ", velocity = " << x[1] 
// //                       << std::endl;
// //             last_event_time = t;
// //         }

// //         // Ensure strict final time by adjusting the step size if necessary
// //         // if (strict_final_time && t > t_end - tolerance) {
// //         //     std::cout << "Adjusting final time step. t = " << t 
// //         //               << ", t_end = " << t_end 
// //         //               << std::endl;
// //         // }
// //     }
// // };

// // // Task to integrate for a single initial condition and store the final state
// // struct integration_task {
// //     state_type initial_condition;
// //     state_type final_state;
// //     double t_start;
// //     double t_end;
// //     double dt;
// //     double jdt;
// //     observer obs;

// //     integration_task(const state_type &init_cond, double t_start_, double t_end_, double dt_, double jdt_, observer obs_)
// //         : initial_condition(init_cond), final_state(init_cond), t_start(t_start_), t_end(t_end_), dt(dt_), jdt(jdt_), obs(obs_) {}

// //     void operator()() {
// //         // typedef runge_kutta_cash_karp54<state_type> stepper_type;
// //         typedef runge_kutta_fehlberg78< state_type > stepper_type;
// //         auto controlled_stepper = make_controlled(1e-6, 1e-6, stepper_type());
// //         // Orbital_Motion orbit(jdt);

// //         const double mu_E = 3.986004418e5;
// //         Orbital_Motion system(mu_E, jdt);
// //         // integrate_adaptive(controlled_stepper, Orbital_Motion(jdt), final_state, t_start, t_end, dt, obs);
// //         integrate_adaptive(controlled_stepper, system, initial_condition, t_start, t_end, dt, obs);
// //         // std::cout << "steps_: " << steps_4  << "t_start: " << t_start  << "t_end: " << t_end << std::endl;

// //     }
// // };




// // Propagator_param Propagator_Parallel_Adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt)
// // {
// //     typedef runge_kutta_fehlberg78< state_type > error_stepper_type;
// //     Propagator_param output;
// //     output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

// //     double t_start = ti;
// //     double t_end = tf;
// //     double dt = 0.01;
// //     double tolerance = 0.5*100000000;
// //     bool strict_final_time = true;

// //     std::vector<integration_task> tasks;
// //     tasks.reserve(ode_in.size1()); 

// //     // Create a task for each initial condition
// //     for (size_t i = 0; i < ode_in.size1(); ++i) {
// //         state_type init_cond(6);
// //         init_cond[0] = ode_in(i, 0);
// //         init_cond[1] = ode_in(i, 1);
// //         init_cond[2] = ode_in(i, 2);
// //         init_cond[3] = ode_in(i, 3);
// //         init_cond[4] = ode_in(i, 4);
// //         init_cond[5] = ode_in(i, 5);

// //         observer obs(t_end, tolerance, strict_final_time);
// //         tasks.emplace_back(init_cond, t_start, t_end, dt, jdt, obs);
// //     }

// //     // Execute integration for each initial condition in parallel
// //     parallel_for(blocked_range<size_t>(0, tasks.size()),
// //         [&](const blocked_range<size_t> &r) {
// //             for (size_t i = r.begin(); i != r.end(); ++i) {
// //                 tasks[i](); // Run the task
// //             }
// //         }
// //     );

// //     // Print the final states after integration
// //     for (size_t i = 0; i < tasks.size(); ++i) {
// //         // std::cout << "Final state for initial condition " << i + 1 << ": "
// //         //           << "position = " << tasks[i].final_state[0] 
// //         //           << ", velocity = " << tasks[i].final_state[1] 
// //         //           << std::endl;

// //         output.ode_out(i,0) = tasks[i].final_state[0];
// //         output.ode_out(i,1) = tasks[i].final_state[1];
// //         output.ode_out(i,2) = tasks[i].final_state[2];

// //         output.ode_out(i,3) = tasks[i].final_state[3];
// //         output.ode_out(i,4) = tasks[i].final_state[4];
// //         output.ode_out(i,5) = tasks[i].final_state[5];
// //     }

// //     return output;
// // }
















// #include <iostream>
// #include <vector>
// #include <cmath>
// #include <boost/numeric/odeint.hpp>
// #include <boost/numeric/ublas/matrix.hpp>
// #include <tbb/parallel_for.h>
// #include <tbb/blocked_range.h>
// #include <mutex>
// #include "Propagator.h"
// #include "Perturbations.h"
// #include "Astro_Functions.h"
// #include "Perturbations.h"
// #include "MatrixOperations.h"
// #include "Astro_Coordinate_Conversion.h"
// #include "MatrixOperations.h"
// #include "SGP4.h"

// using namespace std;
// using namespace boost::numeric::odeint;
// using namespace boost::numeric::ublas;
// using namespace tbb;

// typedef std::vector<double> state_type;

// // void Orbital_Motion(const state_type &x, state_type &dxdt, double t, double jdt) {
// //     double mue = 3.986004418e5; 

// //     ublas::vector<double> perturbing_accelerations = Perturbations(x[0], x[1], x[2], x[3], x[4], x[5], jdt, BC);


// //     dxdt[0] = x[3];
// //     dxdt[1] = x[4];
// //     dxdt[2] = x[5];
// //     dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// //     dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// //     dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// // }

// // class Orbital_Motion {

// //     double mue;
// //     double jdt;

// // public:
// //     Orbital_Motion( double gam ,double jdt ) : mue(gam), jdt(jdt) { }

// //     void operator() ( const state_type &x , state_type &dxdt , const double /* t */ )
// //     {
// //         double BC = 0.0;
// //         double jdt = 0.0;

// //         double rx = x[0]; 
// //         double ry = x[1]; 
// //         double rz = x[2];
// //         double vx = x[3];
// //         double vy = x[4];
// //         double vz = x[5];
// //         // ublas::vector<double> perturbing_accelerations = Perturbations(rx, ry, rz, vx, vy, vz, jdt, BC);
// //         dxdt[0] = x[3];
// //         dxdt[1] = x[4];
// //         dxdt[2] = x[5];
// //         // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(0);
// //         // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(1);
// //         // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(2);
// //         // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// //         // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// //         // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));


// //         double Re = 6378.14;
// //         double J2 = 0.001082;  // J2 value

// //         ublas::vector<double> radn(3);
// //         radn(0) = x[0];
// //         radn(1) = x[1];
// //         radn(2) = x[2];

// //         // J2 perturbation acceleration
// //         double rad = norm_2(radn);
// //         double den = pow( rad, 3 );
// //         double aJ2_factor = -1.5 * J2 * (mue / std::pow(rad, 2)) * std::pow(Re / rad, 2);
// //         double aJ2_common = (1 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2));

// //         dxdt[3] = ((-mue * x[0]) / den) + aJ2_factor * aJ2_common * radn(0) / rad;
// //         dxdt[4] = ((-mue * x[1]) / den) + aJ2_factor * aJ2_common * radn(1) / rad;
// //         dxdt[5] = ((-mue * x[2]) / den) + aJ2_factor * (3 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2)) * radn(2) / rad;

// //     }
// // };



// class Orbital_Motion {

//     double mue;
//     double jdt;

// public:
//     Orbital_Motion( double gam ,double jdt ) : mue(gam), jdt(jdt) { }

//     void operator() ( const state_type &x , state_type &dxdt , const double /* t */ )
//     {
//         double BC = 0.0;
//         double jdt = 0.0;

//         double rx = x[0]; 
//         double ry = x[1]; 
//         double rz = x[2];
//         double vx = x[3];
//         double vy = x[4];
//         double vz = x[5];
//         dxdt[0] = x[3];
//         dxdt[1] = x[4];
//         dxdt[2] = x[5];


//         //---------------------

//         double ttt = (2460537 - 2451545.0) / 36525.0;

//         // Example values for lod, xp, yp, eqeterms, ddpsi, ddeps
//         double lod = -0.0008267;  // Example value
//         double xp = 5.959620656e-07;  // Example value
//         double yp = 2.322330255e-06;  // Example value
//         int eqeterms = 2;  // Example value


//         // std::cout << "yp:" << 2.322330255e-06 << std::endl;

//         double conv = M_PI / (180.0 * 3600.0);
//         double ddpsi = -0.052195 * conv;  // Example value
//         double ddeps = -0.003875 * conv;  // Example value

//         // Transform from ECI to ECEF

//         double reci[3], veci[3], aeci[3];
//         double recef[3], vecef[3], aecef[3];
//         reci[0] = x[0];
//         reci[1] = x[1];
//         reci[2] = x[2];
//         veci[0] = x[3];
//         veci[1] = x[4];
//         veci[2] = x[5];
//         aeci[0] = 0;
//         aeci[1] = 0;
//         aeci[2] = 0;

//         iau80data iau80arr;
//         eOpt opt;
//         ASTROFUNCTIONS::iau80in(iau80arr);
//         opt = e80;

//         COORDINATESYSTEM::eci_2_ecef(reci, veci, aeci, recef, vecef, aecef, iau80arr, e80, ttt, ddpsi, ddeps, 2460537, lod, xp, yp);
  
//         ublas::vector<double> r_ecef(3);
//         r_ecef(0) = reci[0];
//         r_ecef(1) = reci[1];
//         r_ecef(2) = reci[2];
//         ublas::vector<double> v_ecef(3);  
//         v_ecef(0) = veci[0];
//         v_ecef(1) = veci[1];
//         v_ecef(2) = veci[2];
//         //---------------------


//         double Re = 6378.14;
//         double J2 = 0.001082;  // J2 value

//         ublas::vector<double> radn(3);
//         radn(0) = x[0];
//         radn(1) = x[1];
//         radn(2) = x[2];

//         // J2 perturbation acceleration
//         double rad = norm_2(r_ecef);
//         double rad_eci = norm_2(radn);
//         double den = pow( rad, 3 );
//         double aJ2_factor = -1.5 * J2 * (mue / std::pow(rad, 2)) * std::pow(Re / rad, 2);
//         double aJ2_common = (1 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2));

//         dxdt[3] = ((-mue * x[0]) / den) + aJ2_factor * aJ2_common * radn(0) / rad;
//         dxdt[4] = ((-mue * x[1]) / den) + aJ2_factor * aJ2_common * radn(1) / rad;
//         dxdt[5] = ((-mue * x[2]) / den) + aJ2_factor * (3 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2)) * radn(2) / rad;

//     }
// };








// // Event detection function to check if position crosses zero
// bool zero_crossing_event(const state_type &x) {
//     // return (x[0] * x[1] < 0.0);
//     return x[0] >= 0.5*100000000;
// }

// // Observer function to detect events and ensure strict final time, and to push back state and time
// struct StateTime {
//     state_type state;
//     double time;
// };

// struct observer {
//     double t_end;
//     double last_event_time;
//     double tolerance;
//     bool strict_final_time;
//     std::vector<std::vector<double>> &states; // Reference to the external states vector
//     std::vector<double> &times;               // Reference to the external times vector

//     observer(double &t_end_, double &tolerance_, bool &strict_final_time_,
//              std::vector<std::vector<double>> &states_, std::vector<double> &times_)
//         : t_end(t_end_), last_event_time(-1), tolerance(tolerance_), 
//           strict_final_time(strict_final_time_), states(states_), times(times_) {}

//     void operator()(const state_type &x, double t) {
//         if (zero_crossing_event(x) && (t - last_event_time > tolerance)) {
//             std::cout << "Event detected at time t = " << t 
//                       << ", position = " << x[0] 
//                       << ", velocity = " << x[1] 
//                       << std::endl;
//             last_event_time = t;
//         }

//         // Save the state and time to the external vectors
//         states.push_back(x);
//         times.push_back(t);
//     }

//     void print_states_times() const {
//         for (size_t i = 0; i < times.size(); ++i) {
//             int ff = states[i].size()-3;
//             std::cout << "Time: " << times[i] << ", State: [";
//             for (size_t j = 0; j < ff; ++j) {
//                 std::cout << states[i][j];
//                 if (j < ff - 1) {
//                     std::cout << ", ";
//                 }
//             }
//             std::cout << "]" << std::endl;
//         }
//     }
// };

// struct integration_task {
//     state_type initial_condition;
//     state_type final_state;
//     double t_start;
//     double t_end;
//     double dt;
//     double jdt;
//     observer obs;

//     integration_task(const state_type &init_cond, double t_start_, double t_end_, double dt_, double jdt_, observer obs_)
//         : initial_condition(init_cond), final_state(init_cond), t_start(t_start_), t_end(t_end_), dt(dt_), jdt(jdt_), obs(obs_) {}

//     void operator()() {
//         typedef runge_kutta_fehlberg78< state_type > stepper_type;
//         auto controlled_stepper = make_controlled(1e-6, 1e-6, stepper_type());

//         const double mu_E = 3.986004418e5;
//         Orbital_Motion system(mu_E, jdt);

//         integrate_adaptive(controlled_stepper, system, initial_condition, t_start, t_end, dt, obs);

//         obs.print_states_times();
//     }
// };

// Propagator_param Propagator_Parallel_Adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt) {
//     typedef runge_kutta_fehlberg78< state_type > error_stepper_type;
//     Propagator_param output;
//     output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

//     double t_start = ti;
//     double t_end = tf;
//     double dt = 0.01;
//     double tolerance = 0.5 * 100000000;
//     bool strict_final_time = true;

//     std::vector<integration_task> tasks;
//     tasks.reserve(ode_in.size1());

//     std::vector<state_type> states;
//     std::vector<double> times;

//     StateTime ST;

//     // Create a task for each initial condition
//     for (size_t i = 0; i < ode_in.size1(); ++i) {
//         state_type init_cond(6);
//         init_cond[0] = ode_in(i, 0);
//         init_cond[1] = ode_in(i, 1);
//         init_cond[2] = ode_in(i, 2);
//         init_cond[3] = ode_in(i, 3);
//         init_cond[4] = ode_in(i, 4);
//         init_cond[5] = ode_in(i, 5);

//         std::cout << "i: " << i << std::endl;

//         // observer obs(t_end, tolerance, strict_final_time, ST);
//         observer obs(t_end, tolerance, strict_final_time, states, times);

//         tasks.emplace_back(init_cond, t_start, t_end, dt, jdt, obs);
//     }

//     std::cout << "i: 1" << std::endl;

//     // Execute integration for each initial condition in parallel
//     parallel_for(blocked_range<size_t>(0, tasks.size()),
//         [&](const blocked_range<size_t> &r) {
//             for (size_t i = r.begin(); i != r.end(); ++i) {
//                 tasks[i](); // Run the task
//             }
//         }
//     );

//     std::cout << "i: 1--" << std::endl;

//     // Print the final states after integration
//     for (size_t i = 0; i < tasks.size(); ++i) {
//         output.ode_out(i, 0) = tasks[i].final_state[0];
//         output.ode_out(i, 1) = tasks[i].final_state[1];
//         output.ode_out(i, 2) = tasks[i].final_state[2];
//         output.ode_out(i, 3) = tasks[i].final_state[3];
//         output.ode_out(i, 4) = tasks[i].final_state[4];
//         output.ode_out(i, 5) = tasks[i].final_state[5];
//     }

//     return output;
// }


























#include <iostream>
#include <vector>
#include <cmath>

#include <boost/numeric/odeint.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <mutex>
#include "Propagator.h"
#include "Perturbations.h"

#include "Astro_Functions.h"
#include "Perturbations.h"

#include "MatrixOperations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include "SGP4.h"


using namespace std;
using namespace boost::numeric::odeint;
using namespace boost::numeric::ublas;
using namespace tbb;

typedef std::vector<double> state_type;

// Define the harmonic oscillator ODE system
// void Orbital_Motion(const state_type &x, state_type &dxdt, double t, double jdt) {
//     double mue = 3.986004418e5; 

//     ublas::vector<double> perturbing_accelerations = Perturbations(x[0], x[1], x[2], x[3], x[4], x[5], jdt, BC);


//     dxdt[0] = x[3];
//     dxdt[1] = x[4];
//     dxdt[2] = x[5];
//     dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
//     dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
//     dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
// }

// class Orbital_Motion {

//     double mue;
//     double jdt;

// public:
//     Orbital_Motion( double gam ,double jdt ) : mue(gam), jdt(jdt) { }

//     void operator() ( const state_type &x , state_type &dxdt , const double /* t */ )
//     {
//         double BC = 0.0;
//         double jdt = 0.0;

//         double rx = x[0]; 
//         double ry = x[1]; 
//         double rz = x[2];
//         double vx = x[3];
//         double vy = x[4];
//         double vz = x[5];
//         // ublas::vector<double> perturbing_accelerations = Perturbations(rx, ry, rz, vx, vy, vz, jdt, BC);
//         dxdt[0] = x[3];
//         dxdt[1] = x[4];
//         dxdt[2] = x[5];
//         // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(0);
//         // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(1);
//         // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(2);
//         // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
//         // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
//         // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));


//         double Re = 6378.14;
//         double J2 = 0.001082;  // J2 value

//         ublas::vector<double> radn(3);
//         radn(0) = x[0];
//         radn(1) = x[1];
//         radn(2) = x[2];

//         // J2 perturbation acceleration
//         double rad = norm_2(radn);
//         double den = pow( rad, 3 );
//         double aJ2_factor = -1.5 * J2 * (mue / std::pow(rad, 2)) * std::pow(Re / rad, 2);
//         double aJ2_common = (1 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2));

//         dxdt[3] = ((-mue * x[0]) / den) + aJ2_factor * aJ2_common * radn(0) / rad;
//         dxdt[4] = ((-mue * x[1]) / den) + aJ2_factor * aJ2_common * radn(1) / rad;
//         dxdt[5] = ((-mue * x[2]) / den) + aJ2_factor * (3 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2)) * radn(2) / rad;

//     }
// };



class Orbital_Motion {

    double mue;
    double jdt;

public:
    Orbital_Motion( double gam ,double jdt ) : mue(gam), jdt(jdt) { }

    void operator() ( const state_type &x , state_type &dxdt , const double /* t */ )
    {
        double BC = 0.0;
        double jdt = 0.0;

        double rx = x[0]; 
        double ry = x[1]; 
        double rz = x[2];
        double vx = x[3];
        double vy = x[4];
        double vz = x[5];
        dxdt[0] = x[3];
        dxdt[1] = x[4];
        dxdt[2] = x[5];


        //---------------------

        double ttt = (2460537 - 2451545.0) / 36525.0;

        // Example values for lod, xp, yp, eqeterms, ddpsi, ddeps
        double lod = -0.0008267;  // Example value
        double xp = 5.959620656e-07;  // Example value
        double yp = 2.322330255e-06;  // Example value
        int eqeterms = 2;  // Example value


        // std::cout << "yp:" << 2.322330255e-06 << std::endl;

        double conv = M_PI / (180.0 * 3600.0);
        double ddpsi = -0.052195 * conv;  // Example value
        double ddeps = -0.003875 * conv;  // Example value

        // Transform from ECI to ECEF

        double reci[3], veci[3], aeci[3];
        double recef[3], vecef[3], aecef[3];
        reci[0] = x[0];
        reci[1] = x[1];
        reci[2] = x[2];
        veci[0] = x[3];
        veci[1] = x[4];
        veci[2] = x[5];
        aeci[0] = 0;
        aeci[1] = 0;
        aeci[2] = 0;

        iau80data iau80arr;
        eOpt opt;
        ASTROFUNCTIONS::iau80in(iau80arr);
        opt = e80;

        COORDINATESYSTEM::eci_2_ecef(reci, veci, aeci, recef, vecef, aecef, iau80arr, e80, ttt, ddpsi, ddeps, 2460537, lod, xp, yp);
  
        ublas::vector<double> r_ecef(3);
        r_ecef(0) = reci[0];
        r_ecef(1) = reci[1];
        r_ecef(2) = reci[2];
        ublas::vector<double> v_ecef(3);  
        v_ecef(0) = veci[0];
        v_ecef(1) = veci[1];
        v_ecef(2) = veci[2];
        //---------------------


        double Re = 6378.14;
        double J2 = 0.001082;  // J2 value

        ublas::vector<double> radn(3);
        radn(0) = x[0];
        radn(1) = x[1];
        radn(2) = x[2];

        // J2 perturbation acceleration
        double rad = norm_2(r_ecef);
        double rad_eci = norm_2(radn);
        double den = pow( rad, 3 );
        double aJ2_factor = -1.5 * J2 * (mue / std::pow(rad, 2)) * std::pow(Re / rad, 2);
        double aJ2_common = (1 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2));

        dxdt[3] = ((-mue * x[0]) / den) + aJ2_factor * aJ2_common * radn(0) / rad;
        dxdt[4] = ((-mue * x[1]) / den) + aJ2_factor * aJ2_common * radn(1) / rad;
        dxdt[5] = ((-mue * x[2]) / den) + aJ2_factor * (3 - 5 * std::pow(radn(2), 2) / std::pow(rad, 2)) * radn(2) / rad;

    }
};








// Event detection function to check if position crosses zero
bool zero_crossing_event(const state_type &x) {
    // return (x[0] * x[1] < 0.0);
    return x[0] >= 0.5*100000000;
}

// Observer function to detect events and ensure strict final time
struct observer {
    double t_end;
    double last_event_time;
    double tolerance;
    bool strict_final_time;

    observer(double t_end_, double tolerance_, bool strict_final_time_)
        : t_end(t_end_), last_event_time(-1), tolerance(tolerance_), strict_final_time(strict_final_time_) {}

    void operator()(const state_type &x, double t) {
        if (zero_crossing_event(x) && (t - last_event_time > tolerance)) {
            std::cout << "Event detected at time t = " << t 
                      << ", position = " << x[0] 
                      << ", velocity = " << x[1] 
                      << std::endl;
            last_event_time = t;
        }

        // Ensure strict final time by adjusting the step size if necessary
        // if (strict_final_time && t > t_end - tolerance) {
        //     std::cout << "Adjusting final time step. t = " << t 
        //               << ", t_end = " << t_end 
        //               << std::endl;
        // }
    }
};

// Task to integrate for a single initial condition and store the final state
struct integration_task {
    state_type initial_condition;
    state_type final_state;
    double t_start;
    double t_end;
    double dt;
    double jdt;
    observer obs;
    double a_tol;
    double r_tol;

    integration_task(const state_type &init_cond, double t_start_, double t_end_, double dt_, double jdt_, double a_tol_, double r_tol_, observer obs_)
        : initial_condition(init_cond), final_state(init_cond), t_start(t_start_), t_end(t_end_), dt(dt_), jdt(jdt_), a_tol(a_tol_), r_tol(r_tol_), obs(obs_) {}

    void operator()() {
        typedef runge_kutta_cash_karp54<state_type> stepper_type;
        auto controlled_stepper = make_controlled(a_tol, r_tol, stepper_type());
        // Orbital_Motion orbit(jdt);

        const double mu_E = 3.986004418e5;
        Orbital_Motion system(mu_E, jdt);
        // integrate_adaptive(controlled_stepper, Orbital_Motion(jdt), final_state, t_start, t_end, dt, obs);
        integrate_adaptive(controlled_stepper, system, initial_condition, t_start, t_end, dt, obs);
    }
};




Propagator_param Propagator_Parallel_Adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt)
{
    typedef runge_kutta_fehlberg78< state_type > error_stepper_type;
    Propagator_param output;
    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

    double t_start = ti;
    double t_end = tf;
    double dt = 0.01;
    double tolerance = 0.5*100000000;
    bool strict_final_time = true;


     //------------------Full_orbit_of_any_random_initial_conditions------------------
        // double dt = 1;  // Initial time step

        
        // double t = ti;
        // const double mu_E = 3.986004418e5;
        // state_type x_p(6);
        // x_p[0] = ode_in(rand_int,0); 
        // x_p[1] = ode_in(rand_int,1);
        // x_p[2] = ode_in(rand_int,2);
        // x_p[3] = ode_in(rand_int,3);
        // x_p[4] = ode_in(rand_int,4);
        // x_p[5] = ode_in(rand_int,5);

        // // event_detection obs(tf, threshold);

        // std::vector<double> dt_vector;

        // // integrate_adaptive(controlled_stepper, system, x_p, ti, tf, dt, obs);

        // std::vector<state_type> x_vec_2;
        // std::vector<state_type> p_12;
        // std::vector<state_type> p_22;
        // std::vector<state_type> p_32;
        // std::vector<state_type> p_3d2;

        // std::vector<double> times_2;
        // auto controlled_stepper = make_controlled(a_tol, r_tol, error_stepper_type());
        // Orbital_Motion system(mu_E, jdt);

        // size_t steps_4 = integrate_adaptive(controlled_stepper, system , x_p, ti, tf, dt , push_back_state_and_time( x_vec_2 , times_2 ));
        // // std::cout << "steps_4: " << steps_4 << std::endl;
        // for( size_t i=1; i<=steps_4; i++ )
        // {
        //     std::cout << "--------: " << times_2[i] << ", " << times_2[i] - times_2[i-1] << std::endl;
        //     dt_vector.push_back(times_2[i] - times_2[i-1]);
        // }
    
        // std::cout << "--------*-------- " << std::endl;

    //-------------------------------------------------------------------------------
    //-------------------------------------------------------------------------------


    std::vector<integration_task> tasks;
    tasks.reserve(ode_in.size1()); 

    // Create a task for each initial condition
    for (size_t i = 0; i < ode_in.size1(); ++i) {
        state_type init_cond(6);
        init_cond[0] = ode_in(i, 0);
        init_cond[1] = ode_in(i, 1);
        init_cond[2] = ode_in(i, 2);
        init_cond[3] = ode_in(i, 3);
        init_cond[4] = ode_in(i, 4);
        init_cond[5] = ode_in(i, 5);

        observer obs(t_end, tolerance, strict_final_time);
        tasks.emplace_back(init_cond, t_start, t_end, dt, jdt, a_tol, r_tol, obs);
    }

    // Execute integration for each initial condition in parallel
    parallel_for(blocked_range<size_t>(0, tasks.size()),
        [&](const blocked_range<size_t> &r) {
            for (size_t i = r.begin(); i != r.end(); ++i) {
                tasks[i](); // Run the task
            }
        }
    );

    // Print the final states after integration
    for (size_t i = 0; i < tasks.size(); ++i) {
        // std::cout << "Final state for initial condition " << i + 1 << ": "
        //           << "position = " << tasks[i].final_state[0] 
        //           << ", velocity = " << tasks[i].final_state[1] 
        //           << std::endl;

        output.ode_out(i,0) = tasks[i].final_state[0];
        output.ode_out(i,1) = tasks[i].final_state[1];
        output.ode_out(i,2) = tasks[i].final_state[2];

        output.ode_out(i,3) = tasks[i].final_state[3];
        output.ode_out(i,4) = tasks[i].final_state[4];
        output.ode_out(i,5) = tasks[i].final_state[5];
    }

    return output;
}