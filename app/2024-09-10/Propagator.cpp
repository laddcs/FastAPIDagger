#include <iostream>
#include <vector>
#include <cmath>

#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/odeint.hpp>
#include "Propagator.h"
#include "Perturbations.h"

using namespace std;
using namespace boost::numeric::odeint;

typedef std::vector< double > state_type;


class Orbit_Motion {

    double mue;

public:
    Orbit_Motion( double gam ) : mue(gam) { }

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
        // ublas::vector<double> perturbing_accelerations = Perturbations(rx, ry, rz, vx, vy, vz, jdt, BC);

        // ublas::matrix<double> Initial_Ensamble = AMC_Functions::Phase_Space_Map(Initial_Sample, "Normal", par.mu_rv, par.covar_rv);
                // std::cout << "perturbing_accelerations(2)------------------------------------ = " << std::endl;

        dxdt[0] = x[3];
        dxdt[1] = x[4];
        dxdt[2] = x[5];
        // dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(0);
        // dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(1);
        // dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5)) + perturbing_accelerations(2);

        dxdt[3] = ((-mue * x[0]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
        dxdt[4] = ((-mue * x[1]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
        dxdt[5] = ((-mue * x[2]) / pow( ( pow(x[0],2) + pow(x[1],2) + pow(x[2],2) ),1.5));
    }
};


struct push_back_state_and_time
{
    std::vector< state_type >& m_states;
    std::vector< double >& m_times;

    push_back_state_and_time( std::vector< state_type > &states , std::vector< double > &times )
    : m_states( states ) , m_times( times ) { }


    void operator()( const state_type &x , double t )
    {
        m_states.push_back( x );
        m_times.push_back( t );
        // std::cout << "Time step size: " << t << std::endl; 
    }
};


struct event_detection {
    double threshold;
    double t_end;
    double last_event_time;

    event_detection(double t_end_, double threshold) : t_end(t_end_), last_event_time(-1), threshold(threshold) {}


    bool operator()(const std::vector<double> &x, double t) const {
        // return x[0] <= threshold; // Event condition: position crosses the threshold
        return x[0] >= threshold; // Event condition: position crosses the threshold
    }
};

// struct integration_task {
//     state_type initial_condition;
//     double t_start;
//     double t_end;
//     double dt;
//     observer obs;

//     integration_task(const state_type &init_cond, double t_start_, double t_end_, double dt_, observer obs_)
//         : initial_condition(init_cond), t_start(t_start_), t_end(t_end_), dt(dt_), obs(obs_) {}

//     void operator()() const {
//         typedef runge_kutta_cash_karp54<state_type> stepper_type;
//         auto controlled_stepper = make_controlled(1e-6, 1e-6, stepper_type());
//         integrate_adaptive(controlled_stepper, harmonic_oscillator, initial_condition, t_start, t_end, dt, obs);
//     }
// };



Propagator_param Propagator_Adaptive(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, int rand_int, double jdt)
{
    typedef runge_kutta_fehlberg78< state_type > error_stepper_type;
    Propagator_param output;
    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

    state_type x(6);
    const double mu_E = 3.986004418e5;
    double threshold = 0.5*100000000;

    Orbit_Motion system(mu_E);
    typedef runge_kutta_fehlberg78< state_type > stepper_type;
    auto controlled_stepper = make_controlled(a_tol, r_tol, stepper_type());

    double num_particles = ode_in.size1();

    for (size_t i = 0; i < num_particles; ++i)
    {
        double dt = 1;  // Initial time step
        double t = ti;
        x[0] = ode_in(i,0); 
        x[1] = ode_in(i,1);
        x[2] = ode_in(i,2);
        x[3] = ode_in(i,3);
        x[4] = ode_in(i,4);
        x[5] = ode_in(i,5);

        event_detection obs(tf, threshold);

        integrate_adaptive(controlled_stepper, system, x, ti, tf, dt, obs);

        // std::cout << "i = " << i << ", t = " << t << ", x = " << x[0] << ", y = " << x[1] <<  ", z = " << x[2] << ", dt = " << dt << std::endl;
        // std::cout << i << ", " << t << ", " << x[0] << ", " << x[1] <<  ", " << x[2] << ", " << dt << std::endl;

        output.ode_out(i,0) = x[0];
        output.ode_out(i,1) = x[1];
        output.ode_out(i,2) = x[2];

        output.ode_out(i,3) = x[3];
        output.ode_out(i,4) = x[4];
        output.ode_out(i,5) = x[5];
    }
    // std::cout << std::endl << std::endl;

    //------------------Full_orbit_of_any_random_initial_conditions------------------
        double dt = 1;  // Initial time step
        double t = ti;
        state_type x_p(6);
        x_p[0] = ode_in(rand_int,0); 
        x_p[1] = ode_in(rand_int,1);
        x_p[2] = ode_in(rand_int,2);
        x_p[3] = ode_in(rand_int,3);
        x_p[4] = ode_in(rand_int,4);
        x_p[5] = ode_in(rand_int,5);

        event_detection obs(tf, threshold);

        // integrate_adaptive(controlled_stepper, system, x_p, ti, tf, dt, obs);

        std::vector<state_type> x_vec_2;
        std::vector<state_type> p_12;
        std::vector<state_type> p_22;
        std::vector<state_type> p_32;
        std::vector<state_type> p_3d2;

        std::vector<double> times_2;
        size_t steps_4 = integrate_adaptive(controlled_stepper, system , x_p, ti, tf, dt , push_back_state_and_time( x_vec_2 , times_2 ));
        // std::cout << "steps_4: " << steps_4 << std::endl;
        for( size_t i=0; i<=steps_4; i++ )
        {
            // p_12.push_back({times_2[i], x_vec_2[i][0]});
            // p_22.push_back({times_2[i], x_vec_2[i][1]});
            // p_32.push_back({times_2[i], x_vec_2[i][1]});
            // p_3d2.push_back({x_vec_2[i][0], x_vec_2[i][1], x_vec_2[i][2]});
            // std::cout << times_2[i], x_vec_2[i][0] << std::endl;
            // std::cout << "--------: " << times_2[i] << ", " << x_vec_2[i][0] << ", " << x_vec_2[i][1] <<  ", " << x_vec_2[i][2] << ", " << dt << std::endl;
            std::cout << "--------: " << times_2[i] << std::endl;
        }
    
        std::cout << "--------*-------- " << std::endl;

    //-----------
    return output;
};



Propagator_param Propagator_fixed(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol, double jdt)
{
    typedef runge_kutta_fehlberg78< state_type > error_stepper_type;
    Propagator_param output;
    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

    state_type x(6);
    const double mu_E = 3.986004418e5;
    double threshold = 0.5*100000000;

    Orbit_Motion system(mu_E);
    typedef runge_kutta_fehlberg78< state_type > stepper_type;
    auto controlled_stepper = make_controlled(a_tol, r_tol, stepper_type());

    double num_particles = ode_in.size1();

    for (size_t i = 0; i < num_particles; ++i)
    {
        double dt = 1;  // Initial time step
        double t = ti;
        x[0] = ode_in(i,0); 
        x[1] = ode_in(i,1);
        x[2] = ode_in(i,2);
        x[3] = ode_in(i,3);
        x[4] = ode_in(i,4);
        x[5] = ode_in(i,5);

        event_detection event_checker(tf, threshold);

        while (t <= tf) {
            controlled_stepper.try_step(system, x, t, dt);
            if (event_checker(x, t)) {
                std::cout << "Event detected at t = " << t << " with position x = " << x[0] << std::endl;
                break; // Stop integration upon event detection
            }
        }

        // std::cout << "i = " << i << ", t = " << t << ", x = " << x[0] << ", y = " << x[1] <<  ", z = " << x[2] << ", dt = " << dt << std::endl;

        output.ode_out(i,0) = x[0];
        output.ode_out(i,1) = x[1];
        output.ode_out(i,2) = x[2];

        output.ode_out(i,3) = x[3];
        output.ode_out(i,4) = x[4];
        output.ode_out(i,5) = x[5];
    }
    std::cout << std::endl << std::endl;
    return output;
};







Propagator_param Propagator(double ti, double tf, const ublas::matrix<double>& ode_in, double a_tol, double r_tol)
{
    typedef runge_kutta_fehlberg78< state_type > error_stepper_type;

    Propagator_param output;

    output.ode_out = ublas::zero_matrix<double>(ode_in.size1(), ode_in.size2());

    state_type x(6);
    const double mu_E = 3.986004418e5;
    double threshold = 0.5*100000000;

    Orbit_Motion system(mu_E);
    // event_detection event_checker(threshold);

    // Set up the adaptive stepper with a control mechanism
    typedef runge_kutta_fehlberg78< state_type > stepper_type;
    auto controlled_stepper = make_controlled(a_tol, r_tol, stepper_type());

    // auto stepper = make_controlled(a_tol, r_tol, stepper_type());


    double num_particles = ode_in.size1();

    for (size_t i = 0; i < num_particles; ++i)
    {
        double dt = 1;  // Initial time step
        double t = ti;
        x[0] = ode_in(i,0); 
        x[1] = ode_in(i,1);
        x[2] = ode_in(i,2);
        x[3] = ode_in(i,3);
        x[4] = ode_in(i,4);
        x[5] = ode_in(i,5);


        event_detection obs(tf, threshold);

        // Integrate the ODE system with adaptive time step and event detection
        // integrate_adaptive(controlled_stepper, system, x, ti, tf, dt, obs);

        // while (t <= tf) {
        // // Take a step and get the error estimate
        //     // controlled_stepper.try_step(system, x, t, dt);
        //     stepper.do_step(system, x, t, dt);

        //     // Check if the event is detected
        //     if (event_checker(x, t)) {
        //         std::cout << "Event detected at t = " << t << " with position x = " << x[0] << std::endl;
        //         break; // Stop integration upon event detection
        //     }

        //     // Output the current state
        //     // std::cout << "t = " << t << ", x = " << x[0] << ", v = " << x[1] << ", dt = " << dt << std::endl;
        // }


        //   parallel_for(blocked_range<size_t>(0, ode_in.size1()),
        // [&](const blocked_range<size_t> &r) {
        //     for (size_t i = r.begin(); i != r.end(); ++i) {
        //         event_detection obs(tf, tolerance);
        //         integration_task task(initial_conditions[i], t_start, t_end, dt, obs);
        //         task(); // Run the task
        //     }
        // }
        // );

        std::cout << "i = " << i << ", t = " << t << ", x = " << x[0] << ", y = " << x[1] <<  ", z = " << x[2] << ", dt = " << dt << std::endl;

        output.ode_out(i,0) = x[0];
        output.ode_out(i,1) = x[1];
        output.ode_out(i,2) = x[2];

        output.ode_out(i,3) = x[3];
        output.ode_out(i,4) = x[4];
        output.ode_out(i,5) = x[5];
    }

    std::cout << std::endl << std::endl;


    return output;

};