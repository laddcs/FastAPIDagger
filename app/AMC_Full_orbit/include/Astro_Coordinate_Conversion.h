#ifndef _ASTRO_COORDINATE_CONVERSION_H
#define _ASTRO_COORDINATE_CONVERSION_H

#include "Astro_Functions.h"
#include <boost/numeric/ublas/matrix.hpp>

using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;
// iau80data iau80arr;
// eOpt opt;

namespace COORDINATESYSTEM
{
    void tle_2_eci
	(
		// double rgcrf[3], double vgcrf[3], double agcrf[3]
        double r_eci[3], double v_eci[3], double a_eci[3],
        double& sec_r,
        int& year_r, int& mon_r, int& day_r, int& hr_r, int& minute_r
        
	);

    void teme_2_eci
	(
		double rteme[3], double vteme[3], double ateme[3],
		double rgcrf[3], double vgcrf[3], double agcrf[3],
		const iau80data &iau80arr, 
        eOpt opt,
		double ttt, double ddpsi, double ddeps
	);

	void eci_2_ecef
	(
		double reci[3], double veci[3], double aeci[3],
		double recef[3], double vecef[3], double aecef[3],
		const iau80data &iau80arr, 
		eOpt opt,
		double ttt, double ddpsi, double ddeps, double jdut1, 
		double lod, double xp, double yp
	);

	void eci_ecef
	(
		const iau80data &iau80arr, 
		eOpt opt,
		double ttt, double ddpsi, double ddeps, double jdut1, 
		double lod, double xp, double yp,
        std::vector<std::vector<double>> ecef_eci, 
		std::vector<std::vector<double>> eci_ecef
	);

	// ublas::matrix<double> ecef_to_eci
    // (
    //     const iau80data &iau80arr, 
	// 	eOpt opt,
	// 	double ttt, double ddpsi, double ddeps, double jdut1, 
	// 	double lod, double xp, double yp
    // ) ;

	std::tuple<ublas::matrix<double>, ublas::matrix<double>, ublas::matrix<double>> ecef_to_eci(
        const iau80data &iau80arr, 
        eOpt opt,
        double ttt, double ddpsi, double ddeps, double jdut1, 
        double lod, double xp, double yp
    ); 
    
}



#endif