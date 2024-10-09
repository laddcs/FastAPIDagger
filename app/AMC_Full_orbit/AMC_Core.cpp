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
#include "Plotting.h"
#include "nlohmann/json.hpp"


// #include <pybind11/embed.h> // For embedding the interpreter
#include <Python.h>



// namespace ublas = boost::numeric::ublas;
using namespace boost::numeric::ublas;


using namespace MatrixLib;
using namespace COORDINATESYSTEM;
using json = nlohmann::json;


#define _USE_MATH_DEFINES
#define M_PI 3.14159265358979323846  /* M_PI */





// // Helper function to convert a 2D vector to a Python list
// PyObject* vector_to_pylist(const std::vector<std::vector<double>>& coords) {
//     PyObject* pyList = PyList_New(coords.size());
//     for (size_t i = 0; i < coords.size(); ++i) {
//         PyObject* subList = PyList_New(3);
//         for (size_t j = 0; j < coords[i].size(); ++j) {
//             PyList_SetItem(subList, j, PyFloat_FromDouble(coords[i][j]));
//         }
//         PyList_SetItem(pyList, i, subList);
//     }
//     return pyList;
// }


PyObject* matrix_to_pylist(const boost::numeric::ublas::matrix<double>& mat) {
    // Create a new Python list
    PyObject* py_list = PyList_New(mat.size1());  // Create an outer list for rows
    
    // Check if the list was created successfully
    if (!py_list) {
        return nullptr;  // Return nullptr on failure
    }
    
    // Fill the Python list with rows from the boost matrix
    for (std::size_t i = 0; i < mat.size1(); ++i) {
        PyObject* py_row = PyList_New(mat.size2());  // Create a new list for the row
        if (!py_row) {
            Py_DECREF(py_list);  // Clean up previously allocated memory
            return nullptr;  // Return nullptr on failure
        }
        
        for (std::size_t j = 0; j < mat.size2(); ++j) {
            PyObject* py_value = PyFloat_FromDouble(mat(i, j));  // Convert to Python float
            PyList_SetItem(py_row, j, py_value);  // Set item (steals reference)
        }
        
        PyList_SetItem(py_list, i, py_row);  // Set the row in the outer list (steals reference)
    }
    
    return py_list;  // Return the populated list
}



void AMC_Core_function
(
    const Params& par
)
{
    // std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    json jsonData;
    nlohmann::json dataArray = nlohmann::json::array();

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


    // std::cout << "Discrepancy: " << Discrp << std::endl;
    // std::cout << "Discrepancy Part 1: " << Discrp_pt1 << std::endl;
    // std::cout << "Discrepancy Part 2: " << Discrp_pt2 << std::endl;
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

    std::cout << "par.year: " << par.year << std::endl;
    SGP4Funcs::jday_SGP4(par.year, par.month, par.day, par.hour, par.minute, par.seconds, jd, jdFrac);

    std::cout << "jd: " << jd << std::endl;
    std::cout << "jdFrac: " << jdFrac << std::endl;

    ublas::vector<double> jd_vec(par.time_vector_len);
    jd_vec(0) = jd + jdFrac;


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

    ublas::matrix<double> Propagated_Particles_JSON(Initial_Ensamble.size1(), Initial_Ensamble.size2());
    Propagated_Particles_JSON = Initial_Ensamble;
    std::cout << "---------------Propagated_Particles_JSON.size1()-------------------: " << Propagated_Particles_JSON.size1() << std::endl;
    // for (size_t i = 0; i < Propagated_Particles_JSON.size1(); ++i)
    // {
    //     std::cout << "-----: " << Propagated_Particles_JSON(i,0) << " " << Propagated_Particles_JSON(i,1) << " " << Propagated_Particles_JSON(i,2) << std::endl;
    // }

    // std::size_t old_row_size = Initial_Ensamble.size1();
    // std::size_t new_row_size = Initial_Ensamble.size1() + 5;
    // Propagated_Particles_JSON.resize(new_row_size, Initial_Ensamble.size2(), true);  // false to reset values
    // for (size_t i = old_row_size; i < new_row_size; ++i)
    // {
    //     Propagated_Particles_JSON(i,0) = 2;
    //     Propagated_Particles_JSON(i,1) = 4;
    //     Propagated_Particles_JSON(i,2) = 8;
    // }


    //  for (int i = 0; i < 10; ++i) {
    //     nlohmann::json entry;

    //     dataArray.push_back(entry);  // Add the entry to the array
    // }

    for (size_t i = 0; i < Propagated_Particles_JSON.size1(); ++i)
    {
        // nlohmann::json entry;
        std::vector<double> vec = {0.0, i, Propagated_Particles_JSON(i,0), Propagated_Particles_JSON(i,1), Propagated_Particles_JSON(i,2), Propagated_Particles_JSON(i,3), Propagated_Particles_JSON(i,4), Propagated_Particles_JSON(i,5)};
        dataArray.push_back(vec);
        // std::cout << "-----******------: " << Propagated_Particles_JSON(i,0) << " " << Propagated_Particles_JSON(i,1) << " " << Propagated_Particles_JSON(i,2) << std::endl;
    }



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

    std::cout << "Initial_Ensamble_size: " << Initial_Ensamble.size1() << ", " << Initial_Ensamble.size2() << '\n';

    std::ofstream outfile("output.txt");
    for (size_t i = 0; i < Initial_Ensamble.size1(); i++) {
        outfile << 0.0 << ", " << i << ", " << Initial_Ensamble(i,0) << ", " << Initial_Ensamble(i,1) << ", " << Initial_Ensamble(i,2) << ", " << 
        Initial_Ensamble(i,3) << ", " << Initial_Ensamble(i,4) << ", " << Initial_Ensamble(i,5) <<  "\n";
    }


    //---------------------------Obtain_Space_Weather_Data_for_Density--------------------------------//



    FILE *infile;
    // std::string infilename;
    double jdspwstart, jdspwstartFrac;

    std::vector<spwdata> spwarr;
    char longstr[170];
    char str[9], blk[27];
    long int numrecsobs, numrecspred, i, year, mon, day;
    int filelen = 170;
    double jdd, jddFrac;

    spwarr.resize(spwsize);


    infile = fopen("../SW-Last5Years.txt", "r");

    // find beginning of data
    i = 0;
    do{
        fgets(longstr, filelen, infile);
        strncpy(str, &longstr[13], 6);
        str[6] = '\0';
        i = i + 1;
    } 
    while ((strncmp(str, "POINTS", 6) != 0) && (feof(infile) == 0));

            // ---- read number of data points
 
    sscanf(longstr, "%19c %5i ", blk, &numrecsobs);

    std::cout << "numrecsobs-----2: " << numrecsobs << "\n";


    // ---- find epoch date
    fgets(longstr, filelen, infile);
    fgets(longstr, filelen, infile);

    sscanf(longstr, "%4i %3i %3i ", &year, &mon, &day);

    ASTROFUNCTIONS::jday(year, mon, day, 0, 0, 0.0, jdspwstart, jdspwstartFrac);
    ASTROFUNCTIONS::jday(year, mon, day, 0, 0, 0.0, jdspwstart, jdspwstartFrac);
    std::cout << "jdspwstart: " << jdspwstart << "\n";
    jdspwstart = jdspwstart;

    i = 0;

    sscanf(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
        &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
        &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
        &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
        &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
        &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
        &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
        &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);

    ASTROFUNCTIONS::jday(spwarr[i].year, spwarr[i].mon, spwarr[i].day, 0, 0, 0.0, jdd, jddFrac);
    spwarr[i].mjd = int(jdd + jddFrac - 2400000.5);

    for (i = 1; i <= numrecsobs - 1; i++)
    {
        fgets(longstr, filelen, infile);

        sscanf(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
            &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
            &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
            &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
            &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
            &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
            &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
            &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
            // std::cout << "&spwarr[i].year: " << spwarr[i].year << ", i: " << i <<  "\n";
            // std::cout << "&spwarr[i].year: " << spwarr[i].year  << ", spwarr[i].mon: " << spwarr[i].mon  << ", spwarr[i].day: " << spwarr[i].day << ", i: " << i << "\n";

        ASTROFUNCTIONS::jday(spwarr[i].year, spwarr[i].mon, spwarr[i].day, 0, 0, 0.0, jdd, jddFrac);
        spwarr[i].mjd = int(jdd + jddFrac - 2400000.5);
    }

    fgets(longstr, filelen, infile);
    fgets(longstr, filelen, infile);
    fgets(longstr, filelen, infile);


    sscanf(longstr, "%26c %5i ", blk, &numrecspred);
    fgets(longstr, filelen, infile);
//		fgets(longstr, filelen, infile);

    // ---- process predicted records
    std::cout << "----------predicted---------- " << "\n";
    for (i = numrecsobs; i <= numrecsobs + numrecspred-1; i++)
    {
        fgets(longstr, filelen, infile);
        // use d format for integers with leading 0's

        sscanf(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
            &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
            &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
            &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
            &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
            &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
            &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
            &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
            // std::cout << "&spwarr[i].year-------: " << spwarr[i].year  << ", spwarr[i].mon: " << spwarr[i].mon  << ", spwarr[i].day: " << spwarr[i].day << ", i: " << i << "\n";

        ASTROFUNCTIONS::jday(spwarr[i].year, spwarr[i].mon, spwarr[i].day, 0, 0, 0.0, jdd, jddFrac);
        spwarr[i].mjd = int(jdd + jddFrac - 2400000.5);
    }

    int space_weather_arr_len = i;

    //-------------------------Extract relevant columns from spwarr.size() -----------------------------//
    double array_start;
    for (size_t k = 0; k < space_weather_arr_len; k++){
        if(spwarr[k].year == par.year && spwarr[k].mon == par.month && spwarr[k].day == par.day){
            array_start = k;
        }
    }

    ublas::matrix<double> data_nrlmsis(20, 14);
    for (size_t h = array_start-1; h < array_start+20; h++){
       if(h >= array_start){
            data_nrlmsis(h-array_start,0) = spwarr[h].year; /**/ data_nrlmsis(h-array_start,1) = spwarr[h].mon; /**/ data_nrlmsis(h-array_start,2) = spwarr[h].day; /**/ data_nrlmsis(h-array_start,3) = spwarr[h].obsctrf81; /**/ 
            
            data_nrlmsis(h-array_start,4) = spwarr[h-1].obsf10; /**/ data_nrlmsis(h-array_start,5) = spwarr[h].aparr[0]; /**/ data_nrlmsis(h-array_start,6) = spwarr[h].aparr[1]; /**/ data_nrlmsis(h-array_start,7) = spwarr[h].aparr[2]; /**/ 
            
            data_nrlmsis(h-array_start,8) = spwarr[h].aparr[3]; /**/ data_nrlmsis(h-array_start,9) = spwarr[h].aparr[4]; /**/ data_nrlmsis(h-array_start,10) = spwarr[h].aparr[5]; /**/ data_nrlmsis(h-array_start,11) = spwarr[h].aparr[6]; /**/ 
            
            data_nrlmsis(h-array_start,12) = spwarr[h].aparr[7]; /**/ data_nrlmsis(h-array_start,13) = spwarr[h].avgap; 
        }
    }

    // for (size_t i = 0; i < data_nrlmsis.size1(); i++){
    //     for (size_t j = 0; j < data_nrlmsis.size2(); j++){
    //         std::cout << data_nrlmsis(i,j) << ", ";
    //     }
    //     std::cout << "\n";
    // }

    //------------------------------------------------------------------------------------------------//


    fclose(infile);


    //------------------------------------------------------------------------------------------------//
    //------------------------------------------------------------------------------------------------//

    bool re_entry_impact = false;
    ublas::matrix<double> re_entry_ecef(0, 3);
    ublas::vector<double> re_entry_ecef_time(0);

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

                std::cout << "Current_time_index: " << Current_time_index << "\n";
        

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

                // Propagator_param odeint_output = Propagator_sundials_parallel_adaptive(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles, 
                //                                                                          par.atol, par.rtol, rand_int, jd_vec(Current_time_index), re_entry_impact);

                Propagator_param odeint_output = Propagator_sundials_parallel_adaptive(Init_Time, Fin_Time, Monte_Carlo_Sample[Current_time_index - 1].Propagated_Particles, 
                                                                                         par.atol, par.rtol, rand_int, jd_vec(Current_time_index), data_nrlmsis);
                
                // for (const auto& row : odeint_output.generate2DArray) {
                //     for (const auto& elem : row) {
                //         outfile << elem << ", ";
                //     }
                //     outfile << "\n";
                // }

                for (size_t i = 0; i < odeint_output.ode_out.size1(); i++) {
                    // for (const auto& elem : row) {
                    //     outfile << elem << ", ";
                    // }
                    std::vector<double> vec = {Fin_Time, i, odeint_output.ode_out(i,0), odeint_output.ode_out(i,1), odeint_output.ode_out(i,2), odeint_output.ode_out(i,3), odeint_output.ode_out(i,4), odeint_output.ode_out(i,5)};
                    dataArray.push_back(vec);

                    outfile << Fin_Time << ", " << i << ", " << odeint_output.ode_out(i,0) << ", " << odeint_output.ode_out(i,1) << ", " << odeint_output.ode_out(i,2) << ", " << 
                                odeint_output.ode_out(i,3) << ", " << odeint_output.ode_out(i,4) << ", " << odeint_output.ode_out(i,5) << "\n";
                }


                // std::size_t old_row_size = Propagated_Particles_JSON.size1();
                // std::size_t new_row_size = old_row_size + odeint_output.ode_out.size1();
                // Propagated_Particles_JSON.resize(new_row_size, Propagated_Particles_JSON.size2(), true);  // false to reset values
                // for (size_t i = old_row_size; i < new_row_size; ++i)
                // {
                //     Propagated_Particles_JSON(i,0) = odeint_output.ode_out(i-old_row_size,0);
                //     Propagated_Particles_JSON(i,1) = odeint_output.ode_out(i-old_row_size,1);
                //     Propagated_Particles_JSON(i,2) = odeint_output.ode_out(i-old_row_size,2);
                // }

                // std::cout << " ---- deint_output.re_entry_points.size1() ------------ " << odeint_output.re_entry_points.size1() << std::endl;

                if(odeint_output.re_entry_points.size1() > 0.5*par.Initial_Ensemble_size){
                    re_entry_impact = true;

                    re_entry_ecef.resize(odeint_output.re_entry_points.size1(), 3, true);
                    re_entry_ecef_time.resize(odeint_output.re_entry_points.size1(), true);
                    for (size_t j = 0; j < odeint_output.re_entry_points.size1(); j++)
                    {
                        re_entry_ecef_time(j) = odeint_output.re_entry_points(j,0);
                        re_entry_ecef(j, 0) = odeint_output.re_entry_points(j,1); 
                        re_entry_ecef(j, 1) = odeint_output.re_entry_points(j,2); 
                        re_entry_ecef(j, 2) = odeint_output.re_entry_points(j,3); 
                        // std::cout << j << ",  ---- " << odeint_output.re_entry_points(j,0) << ", " << odeint_output.re_entry_points(j,1) << ", " << odeint_output.re_entry_points(j,2) << ", " << odeint_output.re_entry_points(j,3) << std::endl;
                    }
                    break;
                }
                


                // std::cout << "Current_time_index: " << Current_time_index << "\n";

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
                discrep_i(0) = Monte_Carlo_Sample[Current_time_index - 1].Discrepency(0);
                discrep_i(1) = Monte_Carlo_Sample[Current_time_index - 1].Discrepency(1);
                discrep_i(2) = Monte_Carlo_Sample[Current_time_index - 1].Discrepency(2);
                Monte_Carlo_Sample[Current_time_index].Discrepency = discrep_i;
            }

            // std::cout << "Current_time: " << Current_time_index << " " << Fin_Time << std::endl;
            // std::cout << "jd_vec------: " << jd_vec(Current_time_index) << std::endl;


    }
    outfile.close();


      // Insert the data array into the main JSON object with the given structure
    jsonData["PointCloudCartesian(ECEF)"]["data"] = dataArray;

    // Output the JSON object to a file
    std::ofstream file("Point_Cloud_output.json");
    file << jsonData.dump(4);  // Pretty-print with 4 spaces indentation
    file.close();


    if(re_entry_impact){
        std::cout << " Re-entry Detected " << std::endl;
        // ublas::matrix<double> re_entry_lat_lon = ASTROFUNCTIONS::ecef_to_geodetic(re_entry_ecef);

        // PlotData::plot_lat_lon_confidence(re_entry_ecef);

        // Initialize the Python interpreter
    Py_Initialize();

        PyRun_SimpleString("import sys; sys.path.append('../')"); // Adjust the path as necessary


    // Import the Python module
    PyObject* pName = PyUnicode_DecodeFSDefault("python_plotting");
    PyObject* pModule = PyImport_Import(pName);
    Py_DECREF(pName);

    if (pModule != nullptr) {
        // Get the function from the module
        PyObject* pFunc = PyObject_GetAttrString(pModule, "plot_lat_lon_confidence");

        // Check if the function is callable
        if (pFunc && PyCallable_Check(pFunc)) {
            // Convert the C++ vector to a Python list
            PyObject* pArgs = PyTuple_New(1);
            PyObject* py_ecef_coords = matrix_to_pylist(re_entry_ecef);
            PyTuple_SetItem(pArgs, 0, py_ecef_coords);

            // Call the Python function
            PyObject* pValue = PyObject_CallObject(pFunc, pArgs);

            Py_DECREF(pArgs);
            if (pValue != nullptr) {
                Py_DECREF(pValue);
            } else {
                PyErr_Print();
                std::cerr << "Error calling the Python function." << std::endl;
            }
        } else {
            PyErr_Print();
            std::cerr << "Cannot find function 'plot_lat_lon_confidence'" << std::endl;
        }

        Py_XDECREF(pFunc);
        Py_DECREF(pModule);
    } else {
        PyErr_Print();
        std::cerr << "Failed to load 'python_plotting'" << std::endl;
    }

    // Finalize the Python interpreter
    Py_Finalize();





        // std::cout << " --------re_entry_lat_lon SIZE--------- " << re_entry_lat_lon.size1() << std::endl;

        // for (size_t j = 0; j < re_entry_lat_lon.size1(); j++)
        // {
            
        //     std::cout << j << ",  ---- " << re_entry_lat_lon(j,0) << ", " << re_entry_lat_lon(j,1) << std::endl;
        // }
    }
    std::cout << " ----------------- " << std::endl;

    std::chrono::steady_clock::time_point end1 = std::chrono::steady_clock::now();

    std::cout << "Time difference = " << std::chrono::duration_cast<std::chrono::microseconds>(end1 - begin1).count()/1e6 << " sec" << std::endl;


}