#include <iostream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <tuple>
#include <thread>
#include <functional>
#include <future>
#include <atomic>
#include <tbb/tbb.h>
#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>

#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_real_distribution.hpp>
#include <boost/random/uniform_int_distribution.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/range/algorithm/random_shuffle.hpp>
#include <boost/numeric/ublas/matrix_proxy.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/fisher_f.hpp>
// #include <boost/math/distributions/levy.hpp>

#include "AMC_Sub_functions.h"
#include "AMC_Core.h"

using namespace boost::numeric::ublas;
using namespace boost::random;


namespace AMC_Functions
{
    

matrix<double> lhsu(
    const std::vector<double>& xmin, const std::vector<double>& xmax, int nsample
) {
    // Check if xmin and xmax are of the correct size
    if (xmin.size() != xmax.size() || xmin.size() != 6) {
        throw std::invalid_argument("xmin and xmax must be vectors of size 6.");
    }

    int nvar = xmin.size();  // Should be 6 in this case
    matrix<double> ran(nsample, nvar);
    matrix<double> s(nsample, nvar);

    // Random number generation setup
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0.0, 1.0);

    // Fill ran matrix with random numbers
    for (size_t i = 0; i < nsample; ++i) {
        for (size_t j = 0; j < nvar; ++j) {
            ran(i, j) = dis(gen);
        }
    }

    // Process each variable
    for (int j = 0; j < nvar; ++j) {
        // Generate permutation indices
        std::vector<int> idx(nsample);
        std::iota(idx.begin(), idx.end(), 1);

        // Shuffle the indices using std::shuffle
        std::shuffle(idx.begin(), idx.end(), gen);

        // Calculate P
        std::vector<double> P(nsample);
        for (int i = 0; i < nsample; ++i) {
            P[i] = (idx[i] - ran(i, j)) / static_cast<double>(nsample);
        }

        // Update s matrix
        for (int i = 0; i < nsample; ++i) {
            s(i, j) = xmin[j] + P[i] * (xmax[j] - xmin[j]);
        }
    }

    return s;
}






















//     std::tuple<double, double, double> total_discrepancy_compute(const ublas::matrix<double>& Sample_Particles) 
// {
//     int N = Sample_Particles.size2();
//     int num_particles = Sample_Particles.size1();
    
//     double Prev_Discrp_pt1 = 0.0;
//     double Prev_Discrp_pt2 = 0.0;
//     double Discrp = 0.0;
//     double Discrp_pt1 = 0.0;
//     double Discrp_pt2 = 0.0;

//     std::mutex mtx; // Mutex for synchronization

//     auto discrepancy_worker = [&](int start, int end) {
//         double local_Discrp = 0.0;
//         double local_Discrp_pt1 = 0.0;
//         double local_Discrp_pt2 = 0.0;

//         for (int i = start; i <= end; ++i) {
//             ublas::matrix<double> Sub_Sample = ublas::project(Sample_Particles, ublas::range(0, i), ublas::range(0, Sample_Particles.size2()));
//             std::tie(local_Discrp, local_Discrp_pt1, local_Discrp_pt2) = discrepancy_compute(Sub_Sample, N, Prev_Discrp_pt1, Prev_Discrp_pt2);
            
//             std::lock_guard<std::mutex> lock(mtx); // Lock the mutex to update shared variables
//             Prev_Discrp_pt1 += local_Discrp_pt1;
//             Prev_Discrp_pt2 += local_Discrp_pt2;
//             Discrp += local_Discrp;
//             Discrp_pt1 += local_Discrp_pt1;
//             Discrp_pt2 += local_Discrp_pt2;
//         }
//     };

//     const int num_threads = std::thread::hardware_concurrency();
//     const int block_size = num_particles / num_threads;

//     std::vector<std::future<void>> futures;
//     for (int t = 0; t < num_threads; ++t) {
//         int start = t * block_size + 1;
//         int end = (t == num_threads - 1) ? num_particles : (t + 1) * block_size;
//         futures.push_back(std::async(std::launch::async, discrepancy_worker, start, end));
//     }

//     for (auto& future : futures) {
//         future.get();
//     }

//     // Return results
//     return std::make_tuple(Discrp, Prev_Discrp_pt1, Prev_Discrp_pt2);
// }
// //-----------------
//     std::tuple<double, double, double> discrepancy_compute
//     (
//         const ublas::matrix<double>& U_O, 
//         int N, 
//         double Prev_Discrp_pt1, double Prev_Discrp_pt2
//     ) 
//     {
//         ublas::vector<double> candidate = ublas::row(U_O, U_O.size1() - 1);

//         ublas::vector<double> v(candidate.size());
//         std::transform(candidate.begin(), candidate.end(), v.begin(), [](double x) { return std::abs(x - 0.5); });

//         ublas::vector<double> P1_r(candidate.size());
//         std::transform(v.begin(), v.end(), P1_r.begin(), [](double x) { return 1 + (x - x * x) * 0.5; });

//         double Discrp_pt1 = std::accumulate(P1_r.begin(), P1_r.end(), 1.0, std::multiplies<double>());

//         ublas::vector<double> P2_r(U_O.size1());
//         for (size_t i = 0; i < U_O.size1(); ++i) {
//             ublas::vector<double> diff(candidate.size());
//             std::transform(ublas::row(U_O, i).begin(), ublas::row(U_O, i).end(), candidate.begin(), diff.begin(), [](double x, double y) { return std::abs(x - y); });
//             double prod = 1 + 0.5 * (std::abs(U_O(i, 0) - 0.5) + v(0) - diff(0));
//             for (size_t j = 1; j < candidate.size(); ++j) {
//                 prod *= 1 + 0.5 * (std::abs(U_O(i, j) - 0.5) + v(j) - diff(j));
//             }
//             P2_r(i) = prod;
//         }

//         double Discrp_pt2 = 2 * std::accumulate(P2_r.begin(), P2_r.end(), 0.0) - P2_r(P2_r.size() - 1);

//         int num_samples = U_O.size1();
//         double Discrp = std::pow(13.0 / 12.0, N) + (-2 * (Discrp_pt1 + Prev_Discrp_pt1) + (Discrp_pt2 + Prev_Discrp_pt2) / num_samples) / num_samples;

//         return std::make_tuple(Discrp, Discrp_pt1, Discrp_pt2);
//     }



ublas::matrix<double> extract_submatrix(const ublas::matrix<double>& mat, size_t row_start, size_t row_end, size_t col_start, size_t col_end) {
    size_t rows = row_end - row_start;
    size_t cols = col_end - col_start;

    ublas::matrix<double> submat(rows, cols);

    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            submat(i, j) = mat(row_start + i, col_start + j);
        }
    }

    return submat;
}

std::tuple<double, double, double> total_discrepancy_compute(const ublas::matrix<double>& Sample_Particles) 
{
    int N = Sample_Particles.size2();
    int num_particles = Sample_Particles.size1();
    
    double Prev_Discrp_pt1 = 0.0;
    double Prev_Discrp_pt2 = 0.0;
    double Discrp = 0.0;
    double Discrp_pt1 = 0.0;
    double Discrp_pt2 = 0.0;

    tbb::spin_mutex mtx; // Spin mutex for synchronization

    tbb::parallel_for(1, num_particles + 1, [&](int i) {
        ublas::matrix<double> Sub_Sample = extract_submatrix(Sample_Particles, 0, i, 0, Sample_Particles.size2());

        double local_Discrp = 0.0;
        double local_Discrp_pt1 = 0.0;
        double local_Discrp_pt2 = 0.0;

        std::tie(local_Discrp, local_Discrp_pt1, local_Discrp_pt2) = discrepancy_compute(Sub_Sample, N, Prev_Discrp_pt1, Prev_Discrp_pt2);

        // Lock the mutex to update shared variables
        tbb::spin_mutex::scoped_lock lock(mtx);
        Prev_Discrp_pt1 += local_Discrp_pt1;
        Prev_Discrp_pt2 += local_Discrp_pt2;
        Discrp += local_Discrp;
        Discrp_pt1 += local_Discrp_pt1;
        Discrp_pt2 += local_Discrp_pt2;
    });

    // Return results
    return std::make_tuple(Discrp, Prev_Discrp_pt1, Prev_Discrp_pt2);
}

// Function for discrepancy computation
std::tuple<double, double, double> discrepancy_compute
(
    const ublas::matrix<double>& U_O, 
    int N, 
    double Prev_Discrp_pt1, double Prev_Discrp_pt2
) 
{
    ublas::vector<double> candidate(U_O.size2());
    for (size_t j = 0; j < U_O.size2(); ++j) {
        candidate(j) = U_O(U_O.size1() - 1, j);
    }

    ublas::vector<double> v(candidate.size());
    std::transform(candidate.begin(), candidate.end(), v.begin(), [](double x) { return std::abs(x - 0.5); });

    ublas::vector<double> P1_r(candidate.size());
    std::transform(v.begin(), v.end(), P1_r.begin(), [](double x) { return 1 + (x - x * x) * 0.5; });

    double Discrp_pt1 = std::accumulate(P1_r.begin(), P1_r.end(), 1.0, std::multiplies<double>());

    ublas::vector<double> P2_r(U_O.size1());

    // for (size_t i = 0; i < U_O.size1(); ++i) {
    //     ublas::vector<double> diff(candidate.size());
    //     for (size_t j = 0; j < candidate.size(); ++j) {
    //         diff(j) = std::abs(U_O(i, j) - candidate(j));
    //     }
    //     double prod = 1 + 0.5 * (std::abs(U_O(i, 0) - 0.5) + v(0) - diff(0));
    //     for (size_t j = 1; j < candidate.size(); ++j) {
    //         prod *= 1 + 0.5 * (std::abs(U_O(i, j) - 0.5) + v(j) - diff(j));
    //     }
    //     P2_r(i) = prod;
    // }


    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

    

    tbb::parallel_for(tbb::blocked_range<size_t>(0, U_O.size1()),
    [&](const tbb::blocked_range<size_t>& r) {
        for (size_t i = r.begin(); i != r.end(); ++i) {
            ublas::vector<double> diff(candidate.size());
            for (size_t j = 0; j < candidate.size(); ++j) {
                diff(j) = std::abs(U_O(i, j) - candidate(j));
            }
            double prod = 1 + 0.5 * (std::abs(U_O(i, 0) - 0.5) + v(0) - diff(0));
            for (size_t j = 1; j < candidate.size(); ++j) {
                prod *= 1 + 0.5 * (std::abs(U_O(i, j) - 0.5) + v(j) - diff(j));
            }
            P2_r(i) = prod;
        }
    }
);

    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();

    // std::cout << "Time difference = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count()/1e6 << " sec" << std::endl;



    double Discrp_pt2 = 2 * std::accumulate(P2_r.begin(), P2_r.end(), 0.0) - P2_r(P2_r.size() - 1);

    int num_samples = U_O.size1();
    double Discrp = std::pow(13.0 / 12.0, N) + (-2 * (Discrp_pt1 + Prev_Discrp_pt1) + (Discrp_pt2 + Prev_Discrp_pt2) / num_samples) / num_samples;

    return std::make_tuple(Discrp, Discrp_pt1, Discrp_pt2);
}


    




















































    ublas::matrix<double> Phase_Space_Map
    (
        const ublas::matrix<double>& Particles, 
        const std::string& Distribution_Type, 
        const double* Distribution_Parameters,
        const double* Distribution_Parameters2
    ) 
        {
        std::size_t rows = Particles.size1();
        std::size_t cols = Particles.size2();

        // Matrix to store phase space particles
        ublas::matrix<double> Phase_Space_Particles(rows, cols);

        // Select the distribution based on the type
        if (Distribution_Type == "Normal") {
            for (std::size_t j = 0; j < cols; ++j) {
                boost::math::normal dist(Distribution_Parameters[j], Distribution_Parameters2[j]); // 1.0 is a placeholder for stddev
                for (std::size_t i = 0; i < rows; ++i) {
                    double particle = Particles(i, j);
                    Phase_Space_Particles(i, j) = boost::math::quantile(dist, particle);
                }
            }
        } else if (Distribution_Type == "Chisquare") {
            for (std::size_t j = 0; j < cols; ++j) {
                boost::math::chi_squared dist(Distribution_Parameters[j]);
                for (std::size_t i = 0; i < rows; ++i) {
                    double particle = Particles(i, j);
                    Phase_Space_Particles(i, j) = boost::math::quantile(dist, particle);
                }
            }
        } else if (Distribution_Type == "Noncentral F") {
            for (std::size_t j = 0; j < cols; ++j) {
                boost::math::fisher_f dist(Distribution_Parameters[j], Distribution_Parameters2[j]); // 1.0 is a placeholder
                for (std::size_t i = 0; i < rows; ++i) {
                    double particle = Particles(i, j);
                    Phase_Space_Particles(i, j) = boost::math::quantile(dist, particle);
                }
            }
        } else {
            throw std::invalid_argument("Invalid distribution type: " + Distribution_Type);
        }

        return Phase_Space_Particles;
    }





    double calculateMean
    (
        const ublas::vector<double>& vec
    ) 
    {
        double sum = std::accumulate(vec.begin(), vec.end(), 0.0);
        return sum / vec.size();
    }

// Function to perform bootstrap resampling
    // double Acc_bstrp
    // (
    //     const ublas::vector<double>& data, 
    //     int n_resamples
    // ) 
    // {
    //     double sample_mean = AMC_Functions::calculateMean(data);
    //     std::vector<double> bootstrap_distribution;

    //     boost::random::mt19937 gen;
    //     uniform_int_distribution<> dis(0, data.size() - 1);

    //     double Acc;
    //     for (int i = 0; i < n_resamples; ++i) {
    //         ublas::vector<double> resample(data.size());
    //         for (size_t j = 0; j < data.size(); ++j) {
    //             int rnd = dis(gen);
    //             resample(j) = data(rnd);
    //         }
    //         double mean_resample = AMC_Functions::calculateMean(resample);
    //         bootstrap_distribution.push_back(mean_resample);
    //     }

    //     double Var_estimation_error = 0.0;
    //     for (double val : bootstrap_distribution) {
    //         Var_estimation_error += std::pow(val - sample_mean, 2);
    //     }
    //     Var_estimation_error /= n_resamples;

    //     Acc = std::sqrt(Var_estimation_error);

    //     // Output the results
    //     std::cout << "sample_mean: " << sample_mean << std::endl;
    //     std::cout << "Variance Estimation Error: " << Var_estimation_error << std::endl;

    //     return Acc;
    // }

    double Acc_bstrp(const ublas::vector<double>& data, int n_resamples) {
    if (data.size() == 0) {
        throw std::invalid_argument("Input data vector is empty.");
    }

    double sample_mean = AMC_Functions::calculateMean(data);
    std::vector<double> bootstrap_distribution(n_resamples);

    // Parallelized bootstrap resampling using TBB
    tbb::parallel_for(0, n_resamples, [&](int i) {
        // Thread-local random number generator
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<> dis(0, data.size() - 1);

        ublas::vector<double> resample(data.size());
        for (size_t j = 0; j < data.size(); ++j) {
            int rnd = dis(gen);
            resample(j) = data(rnd);
        }
        bootstrap_distribution[i] = AMC_Functions::calculateMean(resample);
    });

    // Parallelized variance estimation error calculation
    double Var_estimation_error = tbb::parallel_reduce(
        tbb::blocked_range<size_t>(0, n_resamples),
        0.0,
        [&](const tbb::blocked_range<size_t>& r, double local_sum) -> double {
            for (size_t i = r.begin(); i != r.end(); ++i) {
                local_sum += std::pow(bootstrap_distribution[i] - sample_mean, 2);
            }
            return local_sum;
        },
        std::plus<double>()
    );

    Var_estimation_error /= n_resamples;
    double Acc = std::sqrt(Var_estimation_error);

    // Output the results
    // std::cout << "sample_mean: " << sample_mean << std::endl;
    // std::cout << "Variance Estimation Error: " << Var_estimation_error << std::endl;

    return Acc;
}



// Particle_Addition_output Particle_Addition(int Current_time_index, struct& Monte_Carlo_Sample, Removed_Particles, struct& par)
// {
//     std::cout << "Current_time_index-----: " << Current_time_index << std::cout; 
//     Particle_Addition_output out;
// }

Particle_Addition_output Particle_Addition(int Ct_index, const MonteCarloSample& Monte_Carlo_loop, ublas::matrix<double> Removed_Particles, const Params& par)
// Particle_Addition_output Particle_Addition(int Ct_index)
{
    Particle_Addition_output data_out;
    // std::cout << "Current_time_index-----: " << Ct_index << std::endl; 
    

    data_out.ct = Ct_index + 1000;


    return data_out;
}
    


} // namespace

