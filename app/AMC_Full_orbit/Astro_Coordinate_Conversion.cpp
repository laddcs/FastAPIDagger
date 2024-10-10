
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <math.h>
#include <iomanip> 

#include "MatrixOperations.h"
#include "Astro_Coordinate_Conversion.h"
#include "MatrixOperations.h"
#include "Astro_Functions.h"
#include "SGP4.h"
#include <boost/numeric/ublas/matrix.hpp>

using namespace boost::numeric::ublas;


#define _USE_MATH_DEFINES
# define M_PI 3.14159265358979323846  /* M_PI */
#define twopi 2*M_PI


using namespace MatrixLib;
using namespace COORDINATESYSTEM;
gravconsttype  whichconst;
iau80data iau80arr;
eOpt opt;

using namespace ASTROFUNCTIONS;
namespace COORDINATESYSTEM
{


	void tle_2_eci
        (
            double r_eci[3], double v_eci[3], double a_eci[3],
            double& sec_r,
            int& year_r, int& mon_r, int& day_r, int& hr_r, int& minute_r
        )
        {
            std::setprecision (15);
            char opsmode = 'a';
            double arcsec2rad = M_PI / (3600.0 * 180.0);
            double rad2arcsec = 1.0 / arcsec2rad;
            double rad2deg = 180.0 / M_PI;
            double deg2rad = M_PI / 180.0;
            double twoM_PI = 2.0 * M_PI;
            whichconst = wgs72;
            int eqeterms = 2;
            double undefined = std::numeric_limits<double>::quiet_NaN();
            double smalle6 = 1.0e-6;
            double smalle8 = 1.0e-8;
            double small = 1.0e-10;
            double smalle12 = 1.0e-12;
            double smalle18 = 1.0e-18;
            double earthrot = 7.292115e-5; // rad / s
            double mu = 398600.4415;
            double infinite = std::numeric_limits<double>::infinity();
            double halfM_PI = M_PI * 0.5;


            // //---------------------//
            std::string longstr1 = "";
            std::string longstr2 = "";

            std::ifstream myfile("../input_tle.txt");
            std::vector<std::string> mylines;
            std::string line;

            while (std::getline(myfile, line)) {
                mylines.push_back(line);
            }

            int lines = mylines.size();
            std::cout << "lines: " << lines << std::endl;

            if (lines >= 2) {
                longstr1 = mylines[lines - 2]; // Second last line
                longstr2 = mylines[lines - 1]; // Last line
            }

        
            const int length_longstr1 = longstr1.length(); 
            char* char_longstr1 = new char[length_longstr1 + 1]; 
            strcpy(char_longstr1, longstr1.c_str()); 

            const int length_longstr2 = longstr2.length(); 
            char* char_longstr2 = new char[length_longstr2 + 1]; 
            strcpy(char_longstr2, longstr2.c_str()); 



            myfile.close();

            // longstr1 and longstr2 now contain the TLE data
            std::cout << "longstr1: " << longstr1 << std::endl;
            std::cout << "longstr2: " << longstr2 << std::endl;

            std::cout << "char_longstr1: " << char_longstr1 << std::endl;
            std::cout << "char_longstr2: " << char_longstr2 << std::endl;

            // double p, a, ecc, incl, node, argp, nu, m, arglat, truelon, lonper;
            // double sec, 
            double jd, jdFrac, rad, tsince, startmfe, stopmfe, deltamin;
            // int  year; int mon; int day; int hr; int minute;
            // char longstr1[130];
            typedef char str3[4];
            str3 monstr[13];
            char outname[64];
            // char longstr2[130];
            elsetrec satrec;
            char typerun = 'v';

            SGP4Funcs::twoline2rv(char_longstr1, char_longstr2, typerun, 'e', opsmode, whichconst,
                        startmfe, stopmfe, deltamin, satrec);
            printf(" %s\n", satrec.satnum);
            // std::cout << "year: " <<  satrec.epochyr <<std::endl;
            std::cout << std::setprecision (15) << "satrec.bstar-------------: " <<  satrec.bstar << std::endl;

            double ro[3];
            double vo[3];
            SGP4Funcs::sgp4(satrec, 0.0, ro, vo);
            std::cout << "Pos_vector: " << ro[0] << " " << ro[1] << " " << ro[2] << std::endl;
            std::cout << "Vel_vector: " << vo[0] << " " << vo[1] << " " << vo[2] << std::endl;

            std::cout << std::setprecision (15) << "satrec.jdsatepoch: " << satrec.jdsatepoch << std::endl;
            std::cout << std::setprecision (15) << "satrec.jdsatepochF: " << satrec.jdsatepochF << std::endl;


            float jdutco = satrec.jdsatepoch;
            float jdut1 = jdutco;
                    
            float ttt = (jdut1-2451545.0)/36525.0;
            float conv = M_PI / (180.0*3600.0);
            float ddpsi = -0.052195 * conv;
            float ddeps = -0.003875 * conv;

            double ateme[3] = {0, 0, 0};

            ASTROFUNCTIONS::iau80in(iau80arr);
            opt = e80;

            teme_2_eci(ro, vo, ateme, r_eci, v_eci, a_eci, iau80arr, e80, ttt, ddpsi, ddeps);

            std::cout << "reci_vector: " << r_eci[0] << " " << r_eci[1] << " " << r_eci[2] << std::endl;
            std::cout << "veci_vector: " << v_eci[0] << " " << v_eci[1] << " " << v_eci[2] << std::endl;

            std::cout << "satrec.epochyr--: " <<  satrec.epochyr << std::endl;
            if (satrec.epochyr < 57)
			    year_r = satrec.epochyr + 2000;
		    else
			    year_r = satrec.epochyr + 1900;
            SGP4Funcs::days2mdhms_SGP4(year_r, satrec.epochdays, mon_r, day_r, hr_r, minute_r, sec_r);

            std::cout << "mon--: " <<  mon_r << std::endl;
            std::cout << "day: " <<  day_r << std::endl;
            std::cout << "hr: " <<  hr_r << std::endl;
            std::cout << "min: " <<  minute_r << std::endl;
            std::cout << "sec--: " << sec_r << std::endl;

            delete[] char_longstr1;
            delete[] char_longstr2;

                
        }



    void teme_2_eci
	(
		double rteme[3], double vteme[3], double ateme[3],
		double rgcrf[3], double vgcrf[3], double agcrf[3],
		const iau80data &iau80arr, 
		eOpt opt,
		double ttt, double ddpsi, double ddeps
	)
	{
		std::cout << "1-hey: " << std::endl;
		// ASTROFUNCTIONS::iau80in(iau80arr);
		std::vector< std::vector<double> > prec, nut, temp, tempmat, nutp, precp, eqep;
		std::vector< std::vector<double> > eqe = std::vector< std::vector<double> >(3, std::vector<double>(3));
		double psia, wa, epsa, chia, deltapsi, deltaeps, trueeps, meaneps, omega, eqeg;

		precess(ttt, e80, psia, wa, epsa, chia, prec);
		nutation(ttt, ddpsi, ddeps, iau80arr, e80, deltapsi, deltaeps, trueeps, meaneps, omega, nut);

		// ------------------------find eqeg----------------------
		// rotate teme through just geometric terms
		eqeg = deltapsi * cos(meaneps);
		eqeg = fmod(eqeg, twopi);

		eqe[0][0] = cos(eqeg);
		eqe[0][1] = sin(eqeg);
		eqe[0][2] = 0.0;
		eqe[1][0] = -sin(eqeg);
		eqe[1][1] = cos(eqeg);
		eqe[1][2] = 0.0;
		eqe[2][0] = 0.0;
		eqe[2][1] = 0.0;
		eqe[2][2] = 1.0;

		
		// MatrixLib::MatrixTranspose(nut, nutp);
		// MatrixLib::MatrixTranspose(prec, precp);

		// MatrixLib::MatrixMultiplication(nutp, precp, temp);
		// MatrixLib::MatrixMultiplication(eqe, temp, tempmat);

		// MatrixLib::MatrixVectorMultiplication_double(tempmat, rgcrf, rteme);
		// MatrixLib::MatrixVectorMultiplication_double(tempmat, vgcrf, vteme);
		// MatrixLib::MatrixVectorMultiplication_double(tempmat, agcrf, ateme);


		MatrixLib::MatrixTranspose(eqe, eqep);
		MatrixLib::MatrixMultiplication(nut, eqep, temp);
		MatrixLib::MatrixMultiplication(prec, temp, tempmat);

		MatrixLib::MatrixVectorMultiplication_double(tempmat, rteme, rgcrf);
		MatrixLib::MatrixVectorMultiplication_double(tempmat, vteme, vgcrf);
		MatrixLib::MatrixVectorMultiplication_double(tempmat, ateme, agcrf);
	}



	void eci_2_ecef
	(
		double reci[3], double veci[3], double aeci[3],
		double recef[3], double vecef[3], double aecef[3],
		const iau80data &iau80arr, 
		eOpt opt,
		double ttt, double ddpsi, double ddeps, double jdut1, 
		double lod, double xp, double yp
	)
	{
		std::vector< std::vector<double> > prec, nut, temp, tempmat, nutp, precp, eqep, st, stdot, pm;

		std::vector< std::vector<double> > stp, pmp, trans;

		std::vector< std::vector<double> > eqe = std::vector< std::vector<double> >(3, std::vector<double>(3));
		double psia, wa, epsa, chia, deltapsi, deltaeps, trueeps, meaneps, omega, eqeg;

		precess(ttt, e80, psia, wa, epsa, chia, prec);
		nutation(ttt, ddpsi, ddeps, iau80arr, e80, deltapsi, deltaeps, trueeps, meaneps, omega, nut);
		sidereal(jdut1, deltapsi, meaneps, omega, lod, 2, e80, st, stdot);


		double x, y, s, gst, thetasa, omegaearth[3], omgxr[3], omgxomgxr[3],
			rpef[3], vpef[3], apef[3], omgxv[3], tempvec1[3], tempvec[3];


		polarm(xp, yp, ttt, opt, pm);

		MatrixLib::MatrixTranspose(pm, pmp);
		MatrixLib::MatrixTranspose(st, stp);
		MatrixLib::MatrixTranspose(nut, nutp);
		MatrixLib::MatrixTranspose(prec, precp);

		MatrixLib::MatrixMultiplication(stp, nutp, temp);
		MatrixLib::MatrixMultiplication(temp, precp, trans);
		MatrixLib::MatrixVectorMultiplication_double(trans, reci, rpef);
		MatrixLib::MatrixVectorMultiplication_double(pmp, rpef, recef);

		MatrixLib::cross(omegaearth, rpef, omgxr);
		MatrixLib::MatrixVectorMultiplication_double(trans, veci, tempvec1);
		MatrixLib::addvec(1.0, tempvec1, -1.0, omgxr, vpef);
		MatrixLib::MatrixVectorMultiplication_double(pmp, vpef, vecef);

		MatrixLib::addvec(1.0, tempvec1, -1.0, omgxr, vpef);
		MatrixLib::cross(omegaearth, vpef, omgxv);
		MatrixLib::cross(omegaearth, omgxr, omgxomgxr);
		MatrixLib::MatrixVectorMultiplication_double(trans, aeci, tempvec1);
		MatrixLib::addvec(1.0, tempvec1, -1.0, omgxomgxr, tempvec);
		MatrixLib::addvec(1.0, tempvec, -2.0, omgxv, apef);
		MatrixLib::MatrixVectorMultiplication_double(pmp, apef, aecef);
		
	}

    void eci_ecef
	(
		const iau80data &iau80arr, 
		eOpt opt,
		double ttt, double ddpsi, double ddeps, double jdut1, 
		double lod, double xp, double yp,
        std::vector<std::vector<double>> ecef_eci,
        std::vector<std::vector<double>> eci_ecef
	)
	{
		std::vector< std::vector<double> > prec, nut, temp, tempmat, nutp, precp, eqep, st, stdot, pm;

        std::vector< std::vector<double> > temp1, temp2;

		std::vector< std::vector<double> > stp, pmp, trans;

		std::vector< std::vector<double> > eqe = std::vector< std::vector<double> >(3, std::vector<double>(3));
		double psia, wa, epsa, chia, deltapsi, deltaeps, trueeps, meaneps, omega, eqeg;

		precess(ttt, e80, psia, wa, epsa, chia, prec);
		nutation(ttt, ddpsi, ddeps, iau80arr, e80, deltapsi, deltaeps, trueeps, meaneps, omega, nut);
		sidereal(jdut1, deltapsi, meaneps, omega, lod, 2, e80, st, stdot);


		double x, y, s, gst, thetasa, omegaearth[3], omgxr[3], omgxomgxr[3],
			rpef[3], vpef[3], apef[3], omgxv[3], tempvec1[3], tempvec[3];


		polarm(xp, yp, ttt, opt, pm);

		
        MatrixLib::MatrixMultiplication(prec, nut, temp1);
        MatrixLib::MatrixMultiplication(temp1, st, temp2);
        MatrixLib::MatrixMultiplication(temp2, pm, ecef_eci);

        MatrixLib::MatrixTranspose(ecef_eci, eci_ecef);

		
	}


    // ublas::matrix<double> ecef_to_eci
    // (
    //     const iau80data &iau80arr, 
	// 	eOpt opt,
	// 	double ttt, double ddpsi, double ddeps, double jdut1, 
	// 	double lod, double xp, double yp
    // ) 
    std::tuple<ublas::matrix<double>, ublas::matrix<double>, ublas::matrix<double>> ecef_to_eci(
        const iau80data &iau80arr, 
        eOpt opt,
        double ttt, double ddpsi, double ddeps, double jdut1, 
        double lod, double xp, double yp
    ) 
    {   
        ublas::matrix<double> P_N_S(3, 3);
        ublas::matrix<double> ecef_eci(3, 3);
        ublas::matrix<double> pm_matrix(3, 3);

        std::vector< std::vector<double> > prec, nut, temp, tempmat, nutp, precp, eqep, st, stdot, pm;

        std::vector< std::vector<double> > temp1, temp2;

		std::vector< std::vector<double> > stp, pmp, trans;

        std::vector<std::vector<double>> ecefeci;

		double psia, wa, epsa, chia, deltapsi, deltaeps, trueeps, meaneps, omega, eqeg;

        precess(ttt, e80, psia, wa, epsa, chia, prec);
		nutation(ttt, ddpsi, ddeps, iau80arr, e80, deltapsi, deltaeps, trueeps, meaneps, omega, nut);
		sidereal(jdut1, deltapsi, meaneps, omega, lod, 2, e80, st, stdot);
		polarm(xp, yp, ttt, opt, pm);

		
        // MatrixLib::MatrixMultiplication(prec, nut, temp1);
        // MatrixLib::MatrixMultiplication(temp1, st, temp2);
        // MatrixLib::MatrixMultiplication(temp2, pm, ecefeci);

        MatrixLib::MatrixMultiplication(prec, nut, temp1);
        MatrixLib::MatrixMultiplication(temp1, st, temp2);
        MatrixLib::MatrixMultiplication(temp2, pm, ecefeci);

        P_N_S(0,0) = temp2[0][0];
        P_N_S(0,1) = temp2[0][1];
        P_N_S(0,2) = temp2[0][2];

        P_N_S(1,0) = temp2[1][0];
        P_N_S(1,1) = temp2[1][1];
        P_N_S(1,2) = temp2[1][2];

        P_N_S(2,0) = temp2[2][0];
        P_N_S(2,1) = temp2[2][1];
        P_N_S(2,2) = temp2[2][2];


        ecef_eci(0,0) = ecefeci[0][0];
        ecef_eci(0,1) = ecefeci[0][1];
        ecef_eci(0,2) = ecefeci[0][2];

        ecef_eci(1,0) = ecefeci[1][0];
        ecef_eci(1,1) = ecefeci[1][1];
        ecef_eci(1,2) = ecefeci[1][2];

        ecef_eci(2,0) = ecefeci[2][0];
        ecef_eci(2,1) = ecefeci[2][1];
        ecef_eci(2,2) = ecefeci[2][2];

        pm_matrix(0,0) = pm[0][0];
        pm_matrix(0,1) = pm[0][1];
        pm_matrix(0,2) = pm[0][2];

        pm_matrix(1,0) = pm[1][0];
        pm_matrix(1,1) = pm[1][1];
        pm_matrix(1,2) = pm[1][2];

        pm_matrix(2,0) = pm[2][0];
        pm_matrix(2,1) = pm[2][1];
        pm_matrix(2,2) = pm[2][2];

        // return ecef_eci;
        return std::make_tuple(P_N_S, ecef_eci, pm_matrix);


        // MatrixLib::MatrixTranspose(ecef_eci, eci_ecef);

    }











} 