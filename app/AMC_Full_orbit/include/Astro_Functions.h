#ifndef _ASTRO_FUNCTIONS_H
#define _ASTRO_FUNCTIONS_H


#include <iostream>
#include <math.h>
#if defined(_WIN32) || defined(WIN32)
#include <io.h>
#endif
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <vector>
#include <cmath>
#include <fstream>
#include <unordered_map>
#include <boost/numeric/ublas/matrix.hpp>


namespace ublas = boost::numeric::ublas;



#define GRAVITATIONAL_CONSTANTm 3.986004415e14        // m^3/s^2 stk uses .4415
#define GRAVITATIONAL_CONSTANT 398600.4415            // km^3/s^2 stk uses .4415
#define re 6378.1363              // km  stk uses .1363
#define velkmps 7.905366149846074 // Orbital velocity (km/s) at a specific altitude
#define EARTH_ROTATION_RATE 7.292115e-05     // Earth's rotational speed (rad/s)
#define speedoflight 2.99792458e8 // Speed of light (m/s)



typedef enum
{
	e80,
	e96,
	e00a,
	e00b,
	e00cio
} eOpt;

typedef struct iau80data
{
	int    iar80[107][6];
	double rar80[107][5];
} iau80data;

typedef struct spwdata
  {
       double adjf10,  adjctrf81, adjlstf81, obsf10,   obsctrf81, obslstf81, cp;
       int    year,    mon,       day,       mjd,      bsrn,     nd,        avgap,     c9,
              isn,     q,         aparr[8],  kparr[8], sumkp;
  } spwdata;

const int spwsize = 25000;



typedef struct iau00data
{
	double axs0[1600][2];  // reals
	int a0xi[1600][14];  // integers
	double ays0[1275][2];  // reals
	int a0yi[1275][14];  // integers
	double ass0[66][2];  // reals
	int a0si[66][14];  // integers

	double agst[35][2];  // reals
	int agsti[35][14];  // integers

	double apn[1358][2];  // reals
	int apni[1358][14];  // integers
	double ape[1056][2];  // reals
	int apei[1056][14];  // integers

	double appn[678][8];  // reals
	int appni[678][5];  // integers
	double apln[687][5];  // reals
	int aplni[687][14];  // integers
} iau00data;



typedef struct eopdata
{
    double xp,   yp,  dut1, lod,  ddpsi,    ddeps,    dx,   dy;
    int    year, mon, day,  mjd,  dat;
    double x,    y,   s,    deltapsi, deltaeps;
} eopdata;

namespace ASTROFUNCTIONS
{
 
	// void ddpsiddeps_dxdy
	// (
	// 	double ttt, double& ddpsi, double& ddeps,
	// 	MathTimeLib::edirection direct,
	// 	double& dx, double& dy
	// );

	void print_vector
	(
		std::vector<double> vec
	);

	std::unordered_map<std::string, std::string> parseConfigFile
	(
		const std::string& filename
	); 

	void iau80in
	(
		iau80data& iau80arr
	);

	void sethelp
	(
		char& iauhelp, char iauopt
	);

	void gstime00
	(
		double jdut1, double deltapsi, double ttt, const iau00data &iau00arr, eOpt opt, double& gst,
		std::vector< std::vector<double> > &st
	);

	double gstime
	(
		double jdut1
	);

	void lstime
	(
		double lon, double jdut1, double& lst, double& gst
	);


	void fundarg
	(
		double ttt, eOpt opt,
		double& l, double& l1, double& f, double& d, double& omega,
		double& lonmer, double& lonven, double& lonear, double& lonmar,
		double& lonjup, double& lonsat, double& lonurn, double& lonnep,
		double& precrate
	);

	void iau00xys
	(
		double ttt, double ddx, double ddy, eOpt opt,
		const iau00data &iau00arr,
		double& x, double& y, double& s,
		std::vector< std::vector<double> > &nut
	);

	void iau00pn
	(
		double ttt, double ddx, double ddy, eOpt opt,
		iau00data &iau00arr,
		double x, double y, double s,
		std::vector< std::vector<double> > &nut
	);

	void precess
	(
		double ttt, eOpt opt,
		double& psia, double& wa, double& epsa, double& chia,
		std::vector< std::vector<double> > &prec
	);

	void nutation
	(
		double ttt, double ddpsi, double ddeps,
		const iau80data &iau80arr, eOpt opt,
		double& deltapsi, double& deltaeps, double& trueeps, double& meaneps, double& omega,
		std::vector< std::vector<double> > &nut
	);

	void nutation00a
	(
		double ttt, double ddpsi, double ddeps,
		const iau00data &iau00arr, eOpt opt,
		std::vector< std::vector<double> > &tm
	);
		
	void sidereal
	(
		double jdut1, double deltapsi, double meaneps, double omega,
		double lod, int eqeterms, eOpt opt,
		std::vector< std::vector<double> > &st,
		std::vector< std::vector<double> > &stdot
	);

	void polarm
	(
		double xp, double yp, double ttt, eOpt opt, std::vector< std::vector<double> > &pm
	);

	ublas::matrix<double> ecef_to_geodetic
	(
		const ublas::matrix<double>& ecef_coords_km
	);

	ublas::vector<double> ecef_to_geodetic_vector
	(
		const ublas::vector<double>& ecef_coords_km
	);

	void framebias
	(
		char opt,
		double& term1, double& term2, double& term3, std::vector< std::vector<double> > &fb
	);

	void jday
	(
		int year, int mon, int day, int hr, int minute, double sec,
		double& jd, double& jdFrac
	);

	void readspw
	(
		std::vector<spwdata> &spwarr,
		// std::string infilename,
		// char* infilename,
		double& jdspwstart, double& jdspwstartFrac
		// int& arr_len
	);

	void days2mdhms_SGP4
	(
		int year, double days,
		int& mon, int& day, int& hr, int& minute, double& sec
	);

	void jday_to_date_time
	(
		double jd, double jdfrac,
		int& year, int& mon, int& day,
		int& hr, int& minute, double& sec
	);

	bool isLeapYear
	(
		int year
	);

	int dayOfYear
	(
		int year, int month, int day
	);

	void full_JD_to_jd_and_jdfrac
	(
		double jdvec_integrator,
		double& jjd, double& jjdfr 
	);

	void yyyy2yy
	(
		int year, int& firstPart, int& secondPart
	);

	// void eci_ecef
	// (
	// 	double reci[3], double veci[3], double aeci[3],
	// 	MathTimeLib::edirection direct,
	// 	double recef[3], double vecef[3], double aecef[3],
	// 	eOpt opt,
	// 	const iau80data &iau80arr, const iau00data &iau00arr,
	// 	double ttt, double jdut1,
	// 	double lod, double xp, double yp, double ddpsi, double ddeps, double ddx, double ddy,
	// 	std::vector< std::vector<double> > &trans
	// );


	// void eci_ecef00
	// (
	// 	double reci[3], double veci[3],
	// 	MathTimeLib::edirection direct,
	// 	double recef[3], double vecef[3],
	// 	const iau00data &iau00arr, eOpt opt,
	// 	double ttt, double jdut1, double lod, double xp, double yp, int eqeterms, double ddx, double ddy
	// );

	// void itrf_j2k
	// (
	// 	double ritrf[3], double vitrf[3], double aitrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rj2k[3], double vj2k[3], double aj2k[3],
	// 	const iau80data &iau80rec, eOpt opt,
	// 	double ttt, double jdut1, double lod,
	// 	double xp, double yp, int eqeterms,
	// 	std::vector< std::vector<double> > &trans
	// );

	// void ecef_mod
	// (
	// 	double ritrf[3], double vitrf[3], double aitrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rmod[3], double vmod[3], double amod[3],
	// 	const iau80data &iau80rec, eOpt opt,
	// 	double ttt, double jdut1, double lod, double xp,
	// 	double yp, int eqeterms, double ddpsi, double ddeps,
	// 	std::vector< std::vector<double> > &trans
	// );

	// void ecef_tod
	// (
	// 	double ritrf[3], double vitrf[3], double aitrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rtod[3], double vtod[3], double atod[3],
	// 	const iau80data &iau80rec, eOpt opt,
	// 	double ttt, double jdut1, double lod, double xp,
	// 	double yp, int eqeterms, double ddpsi, double ddeps,
	// 	std::vector< std::vector<double> > &trans
	// );

	// void ecef_pef
	// (
	// 	double ritrf[3], double vitrf[3], double aitrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rpef[3], double vpef[3], double apef[3],
	// 	double ttt, double xp, double yp,
	// 	std::vector< std::vector<double> > &trans
	// );

	// void eci_pef
	// (
	// 	double rgcrf[3], double vgcrf[3], double agcrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rpef[3], double vpef[3], double apef[3],
	// 	const iau80data &iau80rec, eOpt opt,
	// 	double ttt, double jdut1, double lod, int eqeterms,
	// 	double ddpsi, double ddeps
	// );

	// void eci_tod
	// (
	// 	double rgcrf[3], double vgcrf[3], double agcrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rtod[3], double vtod[3], double atod[3],
	// 	const iau80data &iau80rec, eOpt opt,
	// 	double ttt, double ddpsi, double ddeps
	// );

	// void eci_mod
	// (
	// 	double rgcrf[3], double vgcrf[3], double agcrf[3],
	// 	MathTimeLib::edirection direct,
	// 	double rmod[3], double vmod[3], double amod[3],
	// 	double ttt
	// );

	// void teme_eci
	// (
	// 	double rteme[3], double vteme[3], double ateme[3],
	// 	MathTimeLib::edirection direct,
	// 	double rgcrf[3], double vgcrf[3], double agcrf[3],
	// 	const iau80data &iau80rec, eOpt opt,
	// 	double ttt, double ddpsi, double ddeps
	// );

	// void teme_ecef
	// (
	// 	double rteme[3], double vteme[3], double ateme[3],
	// 	MathTimeLib::edirection direct,
	// 	double recef[3], double vecef[3], double aecef[3],
	// 	double ttt, double jdut1, double lod, double xp, double yp, int eqeterms
	// );



}

#endif
