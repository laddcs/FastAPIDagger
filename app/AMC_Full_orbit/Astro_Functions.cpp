#include "Astro_Functions.h"
#include <string.h>
#include "MatrixOperations.h"
#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <cstdio>
#include<stdlib.h>
#include<stdio.h>
#include <cmath>


using namespace MatrixLib;

#define _USE_MATH_DEFINES
// const double M_PI = 3.14159265358979323846;

#define M_PI  3.14159265358979323846  /* M_PI */
#define twopi 2*M_PI

namespace ASTROFUNCTIONS
{

	void print_vector
	(
		std::vector<double> vec
	)
	{
		std::cout << "size: " << vec.size() << std::endl;
		for (double d : vec)
			std::cout << d << " ";
			std::cout << std::endl;
	}


	std::unordered_map<std::string, std::string> parseConfigFile
	(
		const std::string& filename
	) 
	{
		std::unordered_map<std::string, std::string> config;
		std::ifstream infile(filename);
		std::string line;

		if (!infile) {
			std::cerr << "Could not open the file!" << std::endl;
			return config;
		}

		while (std::getline(infile, line)) {
			// Ignore comments
			if (line.empty() || line[0] == '#') {
				continue;
			}

			// Find the delimiter (assumed to be '=' here)
			std::size_t delimiterPos = line.find('=');
			if (delimiterPos != std::string::npos) {
				std::string key = line.substr(0, delimiterPos);
				std::string value = line.substr(delimiterPos + 1);

				// Trim whitespace (optional)
				key.erase(0, key.find_first_not_of(" \t\n\r\f\v"));
				key.erase(key.find_last_not_of(" \t\n\r\f\v") + 1);
				value.erase(0, value.find_first_not_of(" \t\n\r\f\v"));
				value.erase(value.find_last_not_of(" \t\n\r\f\v") + 1);

				config[key] = value;
			}
		}

		infile.close();
		return config;
	}

	void iau80in
	(
		// std::string EopLoc,
		iau80data& iau80arr
	)
	{
		// std::cout << "0-hey: " << std::endl;
		FILE *infile;
		double convrt;
		int i, j, ret;

		// ------------------------  implementation   -------------------
		convrt = 0.0001 * M_PI / (180 * 3600.0); 	// 0.0001" to rad

		// std::ifstream infile("../nut80.dat");  // Open the file
		infile = fopen("../nut80.dat", "r");

		for (i = 0; i < 106; i++)
		{
			ret = fscanf(infile, "%d %d %d %d %d %lf %lf %lf %lf %d \n ",
				&iau80arr.iar80[i][0], &iau80arr.iar80[i][1], &iau80arr.iar80[i][2],
				&iau80arr.iar80[i][3], &iau80arr.iar80[i][4],
				&iau80arr.rar80[i][0], &iau80arr.rar80[i][1], &iau80arr.rar80[i][2],
				&iau80arr.rar80[i][3], &j);	

			if (ret == EOF)
			{
				break;      /* get out of loop reading lines � found end of file prematurely */
			}

			for (j = 0; j < 4; j++)
				iau80arr.rar80[i][j] = iau80arr.rar80[i][j] * convrt;
		}
		// std::cout << "0-hey:sdsdsdsd " << std::endl;
		fclose(infile);
	}


	void sethelp
	(
		char& iauhelp, char iauopt
	)
	{
		static char iaustore;

		if (iauopt != ' ')
		{
			iauhelp = iauopt;
			iaustore = iauopt;
		}
		else
			iauhelp = iaustore;
	}


	/* -----------------------------------------------------------------------------
	*
	*                           function gstime
	*
	* --------------------------------------------------------------------------- */

	double gstime
	(
		double jdut1
	)
	{
		const double deg2rad = M_PI / 180.0;
		double       temp, tut1;

		tut1 = (jdut1 - 2451545.0) / 36525.0;
		temp = -6.2e-6* tut1 * tut1 * tut1 + 0.093104 * tut1 * tut1 
			+ (876600.0 * 3600 + 8640184.812866) * tut1 + 67310.54841;  // sec
		temp = fmod(temp * deg2rad / 240.0, twopi); //360/86400 = 1/240, to deg, to rad

		// ------------------------ check quadrants ---------------------
		if (temp < 0.0)
			temp = temp + twopi;

		return temp;
	}

	/* -----------------------------------------------------------------------------
         *
         *                           function fundarg
         * --------------------------------------------------------------------------- */

	void fundarg
	(
		double ttt, eOpt opt,
		double& l, double& l1, double& f, double& d, double& omega,
		double& lonmer, double& lonven, double& lonear, double& lonmar,
		double& lonjup, double& lonsat, double& lonurn, double& lonnep,
		double& precrate
	)
	{
		double deg2rad, oo3600;
		char iauhelp;

		sethelp(iauhelp, ' ');
		deg2rad = M_PI / 180.0;
		oo3600 = 1.0 / 3600.0;
                l = l1 = f = d = omega = lonmer = lonven = lonear = lonmar = lonjup = lonsat = lonurn = lonnep = precrate = 0.0;

            // ---- determine coefficients for various iers nutation theories ----
		// ----  iau-2010 cio theory and iau-2000a theory
		if (opt == e00cio || opt == e00a)
		{
                // ------ form the delaunay fundamental arguments in ", converted to rad
			l = ((((-0.00024470 * ttt + 0.051635) * ttt + 31.8792) * ttt + 1717915923.2178) * ttt + 485868.249036) * oo3600;
			l1 = ((((-0.00001149 * ttt + 0.000136) * ttt - 0.5532) * ttt + 129596581.0481) * ttt + 1287104.793048) * oo3600;
			f = ((((+0.00000417 * ttt - 0.001037) * ttt - 12.7512) * ttt + 1739527262.8478) * ttt + 335779.526232) * oo3600;
			d = ((((-0.00003169 * ttt + 0.006593) * ttt - 6.3706) * ttt + 1602961601.2090) * ttt + 1072260.703692) * oo3600;
			omega = ((((-0.00005939 * ttt + 0.007702) * ttt + 7.4722) * ttt - 6962890.5431) * ttt + 450160.398036) * oo3600;

                // ------ form the planetary arguments in ", converted to rad
			lonmer = (908103.259872 + 538101628.688982  * ttt) * oo3600;
			lonven = (655127.283060 + 210664136.433548  * ttt) * oo3600;
			lonear = (361679.244588 + 129597742.283429  * ttt) * oo3600;
			lonmar = (1279558.798488 + 68905077.493988  * ttt) * oo3600;
			lonjup = (123665.467464 + 10925660.377991  * ttt) * oo3600;
			lonsat = (180278.799480 + 4399609.855732  * ttt) * oo3600;
			lonurn = (1130598.018396 + 1542481.193933  * ttt) * oo3600;
			lonnep = (1095655.195728 + 786550.320744  * ttt) * oo3600;
			precrate = ((1.112022 * ttt + 5028.8200) * ttt) * oo3600;
                // these are close (all in rad) - usually 1e-10, but some are as high as 1e-06
                //lonmer = (4.402608842 + 2608.7903141574 * ttt) % twopi;
                //lonven = (3.176146697 + 1021.3285546211 * ttt) % twopi;
                //lonear = (1.753470314 + 628.3075849991 * ttt) % twopi;
                //lonmar = (6.203480913 + 334.0612426700 * ttt) % twopi;
                //lonjup = (0.599546497 + 52.9690962641 * ttt) % twopi;
                //lonsat = (0.874016757 + 21.3299104960 * ttt) % twopi;
                //lonurn = (5.481293872 + 7.4781598567 * ttt) % twopi;
                //lonnep = (5.311886287 + 3.8133035638 * ttt) % twopi;
                //precrate = (0.024381750 + 0.00000538691 * ttt ) *ttt;
		}

		// ---- iau-2000b theory
		if (opt == e00b)
		{
			// ------ form the delaunay fundamental arguments in deg
			l = (1717915923.2178  * ttt + 485868.249036) * oo3600;
			l1 = (129596581.0481  * ttt + 1287104.79305) * oo3600;
			f = (1739527262.8478  * ttt + 335779.526232) * oo3600;
			d = (1602961601.2090  * ttt + 1072260.70369) * oo3600;
			omega = (-6962890.5431  * ttt + 450160.398036) * oo3600;

			// ------ form the planetary arguments in deg
			lonmer = 0.0;
			lonven = 0.0;
			lonear = 0.0;
			lonmar = 0.0;
			lonjup = 0.0;
			lonsat = 0.0;
			lonurn = 0.0;
			lonnep = 0.0;
			precrate = 0.0;
                // instead uses a constant rate
                // dplan = -0.135 * oo3600 * deg2rad;
                // deplan = 0.388 * oo3600 * deg2rad;
		}

		// ---- iau-1996 theory
		if (opt == e96)
		{
			// ------ form the delaunay fundamental arguments in deg
			l = ((((-0.00024470 * ttt + 0.051635) * ttt + 31.8792) * ttt + 1717915923.2178) * ttt) * oo3600 + 134.96340251;
			l1 = ((((-0.00001149 * ttt - 0.000136) * ttt - 0.5532) * ttt + 129596581.0481) * ttt) * oo3600 + 357.52910918;
			f = ((((+0.00000417 * ttt + 0.001037) * ttt - 12.7512) * ttt + 1739527262.8478) * ttt) * oo3600 + 93.27209062;
			d = ((((-0.00003169 * ttt + 0.006593) * ttt - 6.3706) * ttt + 1602961601.2090) * ttt) * oo3600 + 297.85019547;
			omega = ((((-0.00005939 * ttt + 0.007702) * ttt + 7.4722) * ttt - 6962890.2665) * ttt) * oo3600 + 125.04455501;
			// ------ form the planetary arguments in deg
			lonmer = 0.0;
			lonven = 181.979800853 + 58517.8156748   * ttt;
			lonear = 100.466448494 + 35999.3728521   * ttt;
			lonmar = 355.433274605 + 19140.299314    * ttt;
			lonjup = 34.351483900 + 3034.90567464  * ttt;
			lonsat = 50.0774713998 + 1222.11379404  * ttt;
			lonurn = 0.0;
			lonnep = 0.0;
			precrate = (0.0003086 * ttt + 1.39697137214) * ttt;
		}

		// ---- iau-1980 theory
		if (opt == e80)
		{
			// ------ form the delaunay fundamental arguments in deg
			l = ((((0.064) * ttt + 31.310) * ttt + 1717915922.6330) * ttt) * oo3600 + 134.96298139;
			l1 = ((((-0.012) * ttt - 0.577) * ttt + 129596581.2240) * ttt) * oo3600 + 357.52772333;
			f = ((((0.011) * ttt - 13.257) * ttt + 1739527263.1370) * ttt) * oo3600 + 93.27191028;
			d = ((((0.019) * ttt - 6.891) * ttt + 1602961601.3280) * ttt) * oo3600 + 297.85036306;
			omega = ((((0.008) * ttt + 7.455) * ttt - 6962890.5390) * ttt) * oo3600 + 125.04452222;
			// ------ form the planetary arguments in deg
			// iers tn13 shows no planetary
			// seidelmann shows these equations
			// circ 163 shows no planetary
			// ???????
			lonmer = 252.3 + 149472.0  * ttt;
			lonven = 179.9 + 58517.8  * ttt;
			lonear = 98.4 + 35999.4  * ttt;
			lonmar = 353.3 + 19140.3  * ttt;
			lonjup = 32.3 + 3034.9  * ttt;
			lonsat = 48.0 + 1222.1  * ttt;
			lonurn = 0.0;
			lonnep = 0.0;
			precrate = 0.0;
		}

		// ---- convert units from deg to rad
		l = fmod(l, 360.0)      *  deg2rad;
		l1 = fmod(l1, 360.0)     *  deg2rad;
		f = fmod(f, 360.0)      *  deg2rad;
		d = fmod(d, 360.0)      *  deg2rad;
		omega = fmod(omega, 360.0)  *  deg2rad;

		lonmer = fmod(lonmer, 360.0) * deg2rad;
		lonven = fmod(lonven, 360.0) * deg2rad;
		lonear = fmod(lonear, 360.0) * deg2rad;
		lonmar = fmod(lonmar, 360.0) * deg2rad;
		lonjup = fmod(lonjup, 360.0) * deg2rad;
		lonsat = fmod(lonsat, 360.0) * deg2rad;
		lonurn = fmod(lonurn, 360.0) * deg2rad;
		lonnep = fmod(lonnep, 360.0) * deg2rad;
		precrate = fmod(precrate, 360.0) * deg2rad;

		if (iauhelp == 'y')
		{
			printf("fa %11.7f  %11.7f  %11.7f  %11.7f  %11.7f deg \n", l * 180 / M_PI, l1 * 180 / M_PI, f * 180 / M_PI, d * 180 / M_PI, omega * 180 / M_PI);
			printf("fa %11.7f  %11.7f  %11.7f  %11.7f deg \n", lonmer * 180 / M_PI, lonven * 180 / M_PI, lonear * 180 / M_PI, lonmar * 180 / M_PI);
			printf("fa %11.7f  %11.7f  %11.7f  %11.7f deg \n", lonjup * 180 / M_PI, lonsat * 180 / M_PI, lonurn * 180 / M_PI, lonnep * 180 / M_PI);
			printf("fa %11.7f  \n", precrate * 180 / M_PI);
		}
	}  // procedure fundarg


	void precess
	(
		double ttt, eOpt opt,
		double& psia, double& wa, double& epsa, double& chia,
		std::vector< std::vector<double> > &prec
	)
	{
		prec.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = prec.begin(); it != prec.end(); ++it)
			it->resize(3);
		std::vector< std::vector<double> > p1, p2, p3, p4, tr1, tr2;
		double convrt, zeta, theta, z, coszeta, sinzeta, costheta, sintheta,
			cosz, sinz, oblo;
		char iauhelp;
		sethelp(iauhelp, ' ');

		convrt = M_PI / (180.0 * 3600.0);

		// ------------------- iau 77 precession angles --------------------
		if ((opt == e80) | (opt == e96))
		{
			oblo = 84381.448; // "
			psia = ((-0.001147 * ttt - 1.07259) * ttt + 5038.7784) * ttt; // "
			wa = ((-0.007726 * ttt + 0.05127) * ttt) + oblo;
			epsa = ((0.001813 * ttt - 0.00059) * ttt - 46.8150) * ttt + oblo;
			chia = ((-0.001125 * ttt - 2.38064) * ttt + 10.5526) * ttt;

			zeta = ((0.017998 * ttt + 0.30188) * ttt + 2306.2181) * ttt; // "
			theta = ((-0.041833 * ttt - 0.42665) * ttt + 2004.3109) * ttt;
			z = ((0.018203 * ttt + 1.09468) * ttt + 2306.2181) * ttt;
		}
		// ------------------ iau 00 precession angles -------------------
		else
		{
			oblo = 84381.406; // "
			psia = ((((-0.0000000951 * ttt + 0.000132851) * ttt - 0.00114045) * ttt - 1.0790069) * ttt + 5038.481507) * ttt; // "
			wa = ((((0.0000003337 * ttt - 0.000000467) * ttt - 0.00772503) * ttt + 0.0512623) * ttt - 0.025754) * ttt + oblo;
			epsa = ((((-0.0000000434 * ttt - 0.000000576) * ttt + 0.00200340) * ttt - 0.0001831) * ttt - 46.836769) * ttt + oblo;
			chia = ((((-0.0000000560 * ttt + 0.000170663) * ttt - 0.00121197) * ttt - 2.3814292) * ttt + 10.556403) * ttt;

			zeta = ((((-0.0000003173 * ttt - 0.000005971) * ttt + 0.01801828) * ttt + 0.2988499) * ttt + 2306.083227) * ttt + 2.650545; // "
			theta = ((((-0.0000001274 * ttt - 0.000007089) * ttt - 0.04182264) * ttt - 0.4294934) * ttt + 2004.191903) * ttt;
			z = ((((0.0000002904 * ttt - 0.000028596) * ttt + 0.01826837) * ttt + 1.0927348) * ttt + 2306.077181) * ttt - 2.650545;
		}

		// convert units to rad
		psia = psia * convrt;
		wa = wa * convrt;
		oblo = oblo * convrt;
		epsa = epsa * convrt;
		chia = chia * convrt;

		zeta = zeta * convrt;
		theta = theta * convrt;
		z = z * convrt;

		if ((opt == e80) | (opt == e96))
		{
			coszeta = cos(zeta);
			sinzeta = sin(zeta);
			costheta = cos(theta);
			sintheta = sin(theta);
			cosz = cos(z);
			sinz = sin(z);

			// ----------------- form matrix  mod to gcrf ------------------
			prec[0][0] = coszeta * costheta * cosz - sinzeta * sinz;
			prec[0][1] = coszeta * costheta * sinz + sinzeta * cosz;
			prec[0][2] = coszeta * sintheta;
			prec[1][0] = -sinzeta * costheta * cosz - coszeta * sinz;
			prec[1][1] = -sinzeta * costheta * sinz + coszeta * cosz;
			prec[1][2] = -sinzeta * sintheta;
			prec[2][0] = -sintheta * cosz;
			prec[2][1] = -sintheta * sinz;
			prec[2][2] = costheta;

		}
		else
		{
			MatrixLib::RotationZ(-chia, p1);
			MatrixLib::RotationX(wa, p2);
			MatrixLib::RotationZ(psia, p3);
			MatrixLib::RotationX(-oblo, p4);
			MatrixLib::MatrixMultiplication(p4, p3, tr1);
			MatrixLib::MatrixMultiplication(tr1, p2, tr2);
			MatrixLib::MatrixMultiplication(tr2, p1, prec);
		}
		// printf("pr %11.7f  %11.7f  %11.7f %11.7fdeg \n", psia * 180 / M_PI, wa * 180 / M_PI, epsa * 180 / M_PI, chia * 180 / M_PI);

		// if (iauhelp == 'y')
		// {
		// 	printf("pr %11.7f  %11.7f  %11.7f %11.7fdeg \n", psia * 180 / M_PI, wa * 180 / M_PI, epsa * 180 / M_PI, chia * 180 / M_PI);
		// 	printf("pr %11.7f  %11.7f  %11.7fdeg \n", zeta * 180 / M_PI, theta * 180 / M_PI, z * 180 / M_PI);
		// }
	} // procedure precess


        /* -----------------------------------------------------------------------------
        *
        *                           function nutation
        *
        * --------------------------------------------------------------------------- */

	void nutation
	(
		double ttt, double ddpsi, double ddeps,
		const iau80data &iau80arr, eOpt opt,
		double& deltapsi, double& deltaeps, double& trueeps, double& meaneps, double& omega,
		std::vector< std::vector<double> > &nut
	)
	{
		nut.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = nut.begin(); it != nut.end(); ++it)
			it->resize(3);
		// locals
		double deg2rad, l, l1, f, d,
			lonmer, lonven, lonear, lonmar, lonjup, lonsat, lonurn, lonnep, precrate,
			cospsi, sinpsi, coseps, sineps, costrueeps, sintrueeps;
		int  i;
		double tempval;

		char iauhelp;
		sethelp(iauhelp, ' ');

		deg2rad = M_PI / 180.0;

		// ---- determine coefficients for iau 1980 nutation theory ----
		meaneps = ((0.001813  * ttt - 0.00059) * ttt - 46.8150) * ttt + 84381.448;
		meaneps = fmod(meaneps / 3600.0, 360.0);
		meaneps = meaneps * deg2rad;

		fundarg(ttt, opt, l, l1, f, d, omega,
			lonmer, lonven, lonear, lonmar, lonjup, lonsat, lonurn, lonnep, precrate);

		deltapsi = 0.0;
		deltaeps = 0.0;
        for (i = 105; i >= 0; i--)
		{
			tempval = iau80arr.iar80[i][0] * l + iau80arr.iar80[i][1] * l1 + iau80arr.iar80[i][2] * f +
				iau80arr.iar80[i][3] * d + iau80arr.iar80[i][4] * omega;
			deltapsi = deltapsi + (iau80arr.rar80[i][0] + iau80arr.rar80[i][1] * ttt)  *  sin(tempval);
			deltaeps = deltaeps + (iau80arr.rar80[i][2] + iau80arr.rar80[i][3] * ttt) * cos(tempval);
		}

		// --------------- find nutation parameters --------------------
		deltapsi = fmod(deltapsi + ddpsi, twopi);
		deltaeps = fmod(deltaeps + ddeps, twopi);

		trueeps = meaneps + deltaeps;

		cospsi = cos(deltapsi);
		sinpsi = sin(deltapsi);
		coseps = cos(meaneps);
		sineps = sin(meaneps);
		costrueeps = cos(trueeps);
		sintrueeps = sin(trueeps);

		nut[0][0] = cospsi;
		nut[0][1] = costrueeps * sinpsi;
		nut[0][2] = sintrueeps * sinpsi;
		nut[1][0] = -coseps * sinpsi;
		nut[1][1] = costrueeps * coseps * cospsi + sintrueeps * sineps;
		nut[1][2] = sintrueeps * coseps * cospsi - sineps * costrueeps;
		nut[2][0] = -sineps * sinpsi;
		nut[2][1] = costrueeps * sineps * cospsi - sintrueeps * coseps;
		nut[2][2] = sintrueeps * sineps * cospsi + costrueeps * coseps;

		// printf("meaneps %11.7f dp  %11.7f de  %11.7f te  %11.7f  \n", meaneps * 180 / M_PI, deltapsi * 180 / M_PI,
		// 		deltaeps * 180 / M_PI, trueeps * 180 / M_PI);

		// if (iauhelp == 'y')
		// 	printf("meaneps %11.7f dp  %11.7f de  %11.7f te  %11.7f  \n", meaneps * 180 / M_PI, deltapsi * 180 / M_PI,
		// 		deltaeps * 180 / M_PI, trueeps * 180 / M_PI);
	}  //  nutation


		/* ----------------------------------------------------------------------------
		%
		%                           function nutation00a
		%
		* ---------------------------------------------------------------------------- */

	void nutation00a
	(
		double ttt, double ddpsi, double ddeps,
		const iau00data &iau00arr, eOpt opt,
		std::vector< std::vector<double> > &tm
	)
	{
		tm.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = tm.begin(); it != tm.end(); ++it)
			it->resize(3);
		std::vector< std::vector<double> > prec = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > nut = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a1 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a2 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a3 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a4 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a5 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a6 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a7 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a8 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a9 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > a10 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		std::vector< std::vector<double> > tr1 = std::vector< std::vector<double> >(3, std::vector<double>(3));
		double l, l1, f, d, psia, wa, epsa, chia, deltapsi, deltaeps,
			lonmer, lonven, lonear, lonmar, lonjup, lonsat, lonurn, lonnep, precrate;
		int i;
		double tempval, convrt, ttt2, ttt3, ttt4, ttt5, j2d, raan;
		double pnsum, ensum, pplnsum, eplnsum, oblo;

		deltapsi = deltaeps = 0.0;

		// " to rad
		convrt = M_PI / (180.0 * 3600.0);

		ttt2 = ttt * ttt;
		ttt3 = ttt2 * ttt;
		ttt4 = ttt2 * ttt2;
		ttt5 = ttt3 * ttt2;

		fundarg(ttt, opt,  l,  l1,  f,  d,  raan,  lonmer,  lonven,  lonear,  lonmar,
			 lonjup,  lonsat,  lonurn,  lonnep,  precrate);

		// ---- obtain data coefficients
		// iau2006 approach - does not seem to be correct, close though
		if (opt == e00cio)
		{
			// looks like they still use the iau2000a method and adjust
			pnsum = 0.0;
			// data file is not not reveresed
			for (i = 1357; i >= 0; i--)
			{
				tempval = iau00arr.apni[i][0] * l + iau00arr.apni[i][1] * l1 + iau00arr.apni[i][2] * f + iau00arr.apni[i][3] * d + iau00arr.apni[i][4] * raan +
					iau00arr.apni[i][5] * lonmer + iau00arr.apni[i][6] * lonven + iau00arr.apni[i][7] * lonear + iau00arr.apni[i][8] * lonmar +
					iau00arr.apni[i][9] * lonjup + iau00arr.apni[i][10] * lonsat + iau00arr.apni[i][11] * lonurn + iau00arr.apni[i][12] * lonnep + iau00arr.apni[i][13] * precrate;
				if (i > 1319)
					pnsum = pnsum + (iau00arr.apn[i][0] * sin(tempval) + iau00arr.apn[i][1] * cos(tempval)) * ttt;  //note that sin and cos are reveresed between n and e
				else
					pnsum = pnsum + iau00arr.apn[i][0] * sin(tempval) + iau00arr.apn[i][1] * cos(tempval);
			}

			ensum = 0.0;
			// data file is not reveresed
			for (i = 1055; i >= 0; i--)
			{
				tempval = iau00arr.apei[i][0] * l + iau00arr.apei[i][1] * l1 + iau00arr.apei[i][2] * f + iau00arr.apei[i][3] * d + iau00arr.apei[i][4] * raan +
					iau00arr.apei[i][5] * lonmer + iau00arr.apei[i][6] * lonven + iau00arr.apei[i][7] * lonear + iau00arr.apei[i][8] * lonmar +
					iau00arr.apei[i][9] * lonjup + iau00arr.apei[i][10] * lonsat + iau00arr.apei[i][11] * lonurn + iau00arr.apei[i][12] * lonnep + iau00arr.apei[i][13] * precrate;
				if (i > 1036)
					ensum = ensum + (iau00arr.ape[i][0] * cos(tempval) + iau00arr.ape[i][1] * sin(tempval)) * ttt;
				else
					ensum = ensum + iau00arr.ape[i][0] * cos(tempval) + iau00arr.ape[i][1] * sin(tempval);
			}
			//  add planetary and luni-solar components.
			deltapsi = pnsum;  // rad
			deltaeps = ensum;

			// iau2006 corrections to the iau2000a
			j2d = -2.7774e-6 * ttt * convrt;  // rad
			deltapsi = deltapsi + deltapsi * (0.4697e-6 + j2d);  // rad
			deltaeps = deltaeps + deltaeps * j2d;
		}

		if (opt == e00a)
		{
			pnsum = 0.0;
			ensum = 0.0;
			for (i = 677; i >= 0; i--)
			{
				tempval = iau00arr.appni[i][0] * l + iau00arr.appni[i][1] * l1 + iau00arr.appni[i][2] * f + iau00arr.appni[i][3] * d + iau00arr.appni[i][4] * raan;
				// rad
				tempval = fmod(tempval, 2.0 * M_PI);
				//            pnsum = pnsum + (apn[i,1) + apn[i,2)*ttt) * sin(tempval) 
				//                          + (apn[i,5) + apn[i,6)*ttt) * cos(tempval);
				//            ensum = ensum + (apn[i,3) + apn[i,4)*ttt) * cos(tempval) 
				//                          + (apn[i,7) + apn[i,8)*ttt) * sin(tempval);
				// iers doesn't include the last few terms
				pnsum = pnsum + (iau00arr.appn[i][0] + iau00arr.appn[i][1] * ttt) * sin(tempval)
					+ (iau00arr.appn[i][4]) * cos(tempval);
				ensum = ensum + (iau00arr.appn[i][2] + iau00arr.appn[i][3] * ttt) * cos(tempval)
					+ (iau00arr.appn[i][6]) * sin(tempval);
			}

			pplnsum = 0.0;
			eplnsum = 0.0;
			// data file is already reveresed
			for (i = 686; i >= 0; i--)
			{
				tempval = iau00arr.aplni[i][0] * l + iau00arr.aplni[i][1] * l1 + iau00arr.aplni[i][2] * f + iau00arr.aplni[i][3] * d + iau00arr.aplni[i][4] * raan +
					iau00arr.aplni[i][5] * lonmer + iau00arr.aplni[i][6] * lonven + iau00arr.aplni[i][7] * lonear + iau00arr.aplni[i][8] * lonmar +
					iau00arr.aplni[i][9] * lonjup + iau00arr.aplni[i][10] * lonsat + iau00arr.aplni[i][11] * lonurn + iau00arr.aplni[i][12] * lonnep + iau00arr.aplni[i][13] * precrate;
				pplnsum = pplnsum + iau00arr.apln[i][0] * sin(tempval) + iau00arr.apln[i][1] * cos(tempval);
				eplnsum = eplnsum + iau00arr.apln[i][2] * sin(tempval) + iau00arr.apln[i][3] * cos(tempval);
			}

			//  add planetary and luni-solar components.
			deltapsi = pnsum + pplnsum;  // rad
			deltaeps = ensum + eplnsum;
		}

		// 2000b has 77 terms
		if (opt == e00b)
		{
			// not done
		}

		precess(ttt, opt,  psia,  wa,  epsa,  chia, prec);

		oblo = 84381.406 * convrt; // " to rad or 448 - 406 for iau2006????

		// ----------------- find nutation matrix ----------------------
		// mean to true
		MatrixLib::RotationX(epsa + deltaeps, a1);
		MatrixLib::RotationZ(deltapsi, a2);
		MatrixLib::RotationX(-epsa, a3);

		// j2000 to date(precession)
		MatrixLib::RotationZ(-chia, a4);
		MatrixLib::RotationX(wa, a5);
		MatrixLib::RotationZ(psia, a6);
		MatrixLib::RotationX(-oblo, a7);

		// icrs to j2000
		MatrixLib::RotationX(-0.0068192 * convrt, a8);
		MatrixLib::RotationY(0.0417750 * sin(oblo) * convrt, a9);
		//      a9  = RotationY(0.0166170*convrt);
		MatrixLib::RotationZ(0.0146 * convrt, a10);

		MatrixLib::MatrixMultiplication(a5, a4, tr1);
		MatrixLib::MatrixMultiplication(tr1, a6, prec);
		MatrixLib::MatrixMultiplication(a7, prec, tr1);
		MatrixLib::MatrixMultiplication(tr1, a8, prec);
		MatrixLib::MatrixMultiplication(a9, prec,tr1);
		MatrixLib::MatrixMultiplication(tr1, a10, prec);

		MatrixLib::MatrixMultiplication(a2, a1, tr1);
		MatrixLib::MatrixMultiplication(tr1, a3, nut);

		MatrixLib::MatrixMultiplication(prec, nut, tm);
	}   // nutation00a


        /* -----------------------------------------------------------------------------
        *
        *                           function sidereal
        *
        * --------------------------------------------------------------------------- */

	void sidereal
	(
		double jdut1, double deltapsi, double meaneps, double omega,
		double lod, int eqeterms, eOpt opt,
		std::vector< std::vector<double> > &st,
		std::vector< std::vector<double> > &stdot
	)
	{
		st.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = st.begin(); it != st.end(); ++it)
			it->resize(3);
		stdot.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = stdot.begin(); it != stdot.end(); ++it)
			it->resize(3);
		// locals
		double gmst, ast, thetasa, omegaearth, sinast, cosast, era, tut1d;
		char iauhelp;

		sethelp(iauhelp, ' ');

		if (opt == e80 || opt == e96)
		{
			// ------------------------ find gmst --------------------------
			gmst = ASTROFUNCTIONS::gstime(jdut1);

			// ------------------------ find mean ast ----------------------
			if ((jdut1 > 2450449.5) && (eqeterms > 0))
			{
				ast = gmst + deltapsi * cos(meaneps) + 0.00264 * M_PI / (3600 * 180) * sin(omega)
					+ 0.000063 * M_PI / (3600 * 180) * sin(2.0  * omega);
			}
			else
				ast = gmst + deltapsi * cos(meaneps);

			ast = fmod(ast, 2.0 * M_PI);
		}
		else  // IAU 2010 approach
		{
			// julian centuries of ut1
			tut1d = jdut1 - 2451545.0;

			era = M_PI * 2.0 * (0.7790572732640 + 1.00273781191135448 * tut1d);
			era = fmod(era, (2.0 * M_PI));

			ast = era;  // set this for the matrix calcs below
		}


		thetasa = EARTH_ROTATION_RATE * (1.0 - lod / 86400.0);
		omegaearth = thetasa;

		sinast = sin(ast);
		cosast = cos(ast);

		st[0][0] = cosast;
		st[0][1] = -sinast;
		st[0][2] = 0.0;
		st[1][0] = sinast;
		st[1][1] = cosast;
		st[1][2] = 0.0;
		st[2][0] = 0.0;
		st[2][1] = 0.0;
		st[2][2] = 1.0;

		// compute sidereal time rate matrix
		stdot[0][0] = -omegaearth * sinast;
		stdot[0][1] = -omegaearth * cosast;
		stdot[0][2] = 0.0;
		stdot[1][0] = omegaearth * cosast;
		stdot[1][1] = -omegaearth * sinast;
		stdot[1][2] = 0.0;
		stdot[2][0] = 0.0;
		stdot[2][1] = 0.0;
		stdot[2][2] = 0.0;

		// if (iauhelp == 'y')
		// 	printf("st gmst %11.7f ast %11.7f ome  %11.7f \n", gmst * 180 / M_PI, ast * 180 / M_PI, omegaearth * 180 / M_PI);

	}  // procedure sidereal

        /* -----------------------------------------------------------------------------
        *
        *                           function polarm
        * 
        * --------------------------------------------------------------------------- */

	void polarm
	(
		double xp, double yp, double ttt, eOpt opt, std::vector< std::vector<double> > &pm
	)
	{
		pm.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = pm.begin(); it != pm.end(); ++it)
			it->resize(3);
		double cosxp, cosyp, sinxp, sinyp, sp, cossp, sinsp;

		cosxp = cos(xp);
		sinxp = sin(xp);
		cosyp = cos(yp);
		sinyp = sin(yp);

		if ((opt == e80) | (opt == e96))
		{
			pm[0][0] = cosxp;
			pm[0][1] = 0.0;
			pm[0][2] = -sinxp;
			pm[1][0] = sinxp * sinyp;
			pm[1][1] = cosyp;
			pm[1][2] = cosxp * sinyp;
			pm[2][0] = sinxp * cosyp;
			pm[2][1] = -sinyp;
			pm[2][2] = cosxp * cosyp;

			// alternate approach
			//MatrixLib::RotationY(xp, a1);
			//MatrixLib::RotationX(yp, a2);
			//MatrixLib::MatrixMultiplication(a2, a1, pm, 3, 3, 3);
		}
		else
		{
			// approximate sp value in rad
			sp = -47.0e-6 * ttt * M_PI / (180.0 * 3600.0);
			cossp = cos(sp);
			sinsp = sin(sp);

			// form the matrix
			pm[0][0] = cosxp * cossp;
			pm[0][1] = -cosyp * sinsp + sinyp * sinxp * cossp;
			pm[0][2] = -sinyp * sinsp - cosyp * sinxp * cossp;
			pm[1][0] = cosxp * sinsp;
			pm[1][1] = cosyp * cossp + sinyp * sinxp * sinsp;
			pm[1][2] = sinyp * cossp - cosyp * sinxp * sinsp;
			pm[2][0] = sinxp;
			pm[2][1] = -sinyp * cosxp;
			pm[2][2] = cosyp * cosxp;

			// alternate approach
			//MatrixLib::RotationX(yp, a1);
			//MatrixLib::RotationY(xp, a2);
			//MatrixLib::RotationZ(-sp, a3);
			//MatrixLib::MatrixMultiplication(a2, a1, tr1, 3, 3, 3);
			//MatrixLib::MatrixMultiplication(a3, tr1, pm, 3, 3, 3);
		}
	}  //  polarm

	/* -----------------------------------------------------------------------------
	*
	*                           function days2mdhms_SGP4
	*
	* --------------------------------------------------------------------------- */

	void days2mdhms_SGP4
	(
		int year, double days,
		int& mon, int& day, int& hr, int& minute, double& sec
	)
	{
		int i, inttemp, dayofyr;
		double    temp;
		int lmonth[] = { 0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 };

		dayofyr = (int)floor(days);
		/* ----------------- find month and day of month ---------------- */
		if ((year % 4) == 0)
			lmonth[2] = 29;

		i = 1;
		inttemp = 0;
		while ((dayofyr > inttemp + lmonth[i]) && (i < 12))
		{
			inttemp = inttemp + lmonth[i];
			i++;
		}
		mon = i;
		day = dayofyr - inttemp;

		/* ----------------- find hours minutes and seconds ------------- */
		temp = (days - dayofyr) * 24.0;
		hr = (int)floor(temp);
		temp = (temp - hr) * 60.0;
		minute = (int)floor(temp);
		sec = (temp - minute) * 60.0;
	}  // days2mdhms

	/* -----------------------------------------------------------------------------
	*
	*                           function JDay to YYYY MM DD
	* 
	* --------------------------------------------------------------------------- */

	void jday_to_date_time
	(
		double jd, double jdfrac,
		int& year, int& mon, int& day,
		int& hr, int& minute, double& sec
	)
	{
		int leapyrs;
		double dt, days, tu, temp;

		// check jdfrac for multiple days
		if (fabs(jdfrac) >= 1.0)
		{
			jd = jd + floor(jdfrac);
			jdfrac = jdfrac - floor(jdfrac);
		}

		// check for fraction of a day included in the jd
		dt = jd - floor(jd) - 0.5;
		if (fabs(dt) > 0.00000001)
		{
			jd = jd - dt;
			jdfrac = jdfrac + dt;
		}

		/* --------------- find year and days of the year --------------- */
		temp = jd - 2415019.5;
		tu = temp / 365.25;
		year = 1900 + (int)floor(tu);
		leapyrs = (int)floor((year - 1901) * 0.25);

		days = floor(temp - ((year - 1900) * 365.0 + leapyrs));

		/* ------------ check for case of beginning of a year ----------- */
		if (days + jdfrac < 1.0)
		{
			year = year - 1;
			leapyrs = (int)floor((year - 1901) * 0.25);
			days = floor(temp - ((year - 1900) * 365.0 + leapyrs));
		}

		/* ----------------- find remaining data  ------------------------- */
		days2mdhms_SGP4(year, days + jdfrac, mon, day, hr, minute, sec);
	} 


	bool isLeapYear(int year) {
		if ((year % 4 == 0 && year % 100 != 0) || (year % 400 == 0)) {
			return true;  // It's a leap year
		}
		return false;  // Not a leap year
		}

	// Function to calculate the nth day of the year
	int dayOfYear(int year, int month, int day) {
		int daysInMonth[] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};

		if (isLeapYear(year)) {
			daysInMonth[1] = 29;
		}

		int dayOfYear = 0;
		for (int i = 0; i < month - 1; ++i) {
			dayOfYear += daysInMonth[i];
		}
		dayOfYear += day;

		return dayOfYear;
	}

	void full_JD_to_jd_and_jdfrac
	(
		double jdvec_integrator,
		double& jjd, double& jjdfr 
	)
	{
		double jdvec_floor = std::floor(jdvec_integrator);

		if (jdvec_integrator - jdvec_floor == 0.5) {
			jjd = jdvec_integrator;
			jjdfr = 0.0;
		}
		else if (jdvec_integrator - jdvec_floor > 0.5) {
			jjd = jdvec_floor + 0.5;
			jjdfr = jdvec_integrator - jjd;
		}
		else if (jdvec_integrator - jdvec_floor == 0.0) {
			jjd = jdvec_floor - 0.5;
			jjdfr = 0.5;
		}
		else if (jdvec_integrator - jdvec_floor < 0.5) {
			jjd = jdvec_floor - 0.5;
			jjdfr = jdvec_integrator - jjd;
		}
	}

	void yyyy2yy(int year, int& firstPart, int& secondPart) {
		int numDigits = static_cast<int>(log10(year)) + 1;
		int divisor = pow(10, numDigits / 2); 
		firstPart = year / divisor;
		secondPart = year % divisor;
	}



	/* -----------------------------------------------------------------------------
	*
	*                           function ECEF to Lat-Lon
	* 
	* --------------------------------------------------------------------------- */



	ublas::matrix<double> ecef_to_geodetic(const ublas::matrix<double>& ecef_coords_km) {
    const double semi_major_axis_km = 6378.137;      // Earth's semi-major axis in km
    const double semi_minor_axis_km = 6356.752314245; // Earth's semi-minor axis in km

    // Flattening and eccentricities
    double flattening = (semi_major_axis_km - semi_minor_axis_km) / semi_major_axis_km;
    double eccentricity_squared = flattening * (2 - flattening);
    double second_eccentricity_squared = eccentricity_squared / (1.0 - eccentricity_squared);

    // Result matrix to store latitude, longitude, and height
    ublas::matrix<double> geodetic_coords_km(ecef_coords_km.size1(), 3);

    for (size_t i = 0; i < ecef_coords_km.size1(); ++i) {
        double ecef_x_km = ecef_coords_km(i, 0);
        double ecef_y_km = ecef_coords_km(i, 1);
        double ecef_z_km = ecef_coords_km(i, 2);

        // Compute p and theta
        double p_km = std::sqrt(ecef_x_km * ecef_x_km + ecef_y_km * ecef_y_km);
        double theta = std::atan2(ecef_z_km * semi_major_axis_km, p_km * semi_minor_axis_km);

        // Compute sin(theta) and cos(theta) and their cubes
        double sin_theta = std::sin(theta);
        double cos_theta = std::cos(theta);
        double sin_theta_cubed = sin_theta * sin_theta * sin_theta;
        double cos_theta_cubed = cos_theta * cos_theta * cos_theta;

        // Latitude calculation
        double latitude = std::atan2(ecef_z_km + second_eccentricity_squared * semi_minor_axis_km * sin_theta_cubed,
                                     p_km - eccentricity_squared * semi_major_axis_km * cos_theta_cubed);

        // Longitude calculation
        double longitude = std::atan2(ecef_y_km, ecef_x_km);

        // Height calculation
        double v_km = semi_major_axis_km / std::sqrt(1.0 - eccentricity_squared * std::pow(std::sin(latitude), 2));
        double height_km = (p_km / std::cos(latitude)) - v_km;

        // Convert latitude and longitude to degrees
        double lat_degrees = latitude * (180.0 / M_PI);
        double lon_degrees = longitude * (180.0 / M_PI);

        // Store the result (latitude, longitude, height) in the geodetic coordinates matrix
        geodetic_coords_km(i, 0) = lat_degrees;
        geodetic_coords_km(i, 1) = lon_degrees;
        geodetic_coords_km(i, 2) = height_km;
    }

    return geodetic_coords_km;
}

ublas::vector<double> ecef_to_geodetic_vector(const ublas::vector<double>& ecef_coords_km) {
    const double semi_major_axis_km = 6378.137;      // Earth's semi-major axis in km
    const double semi_minor_axis_km = 6356.752314245; // Earth's semi-minor axis in km

    // Flattening and eccentricities
    double flattening = (semi_major_axis_km - semi_minor_axis_km) / semi_major_axis_km;
    double eccentricity_squared = flattening * (2 - flattening);
    double second_eccentricity_squared = eccentricity_squared / (1.0 - eccentricity_squared);

    // Result matrix to store latitude, longitude, and height
    ublas::vector<double> geodetic_coords_km(3);


	double ecef_x_km = ecef_coords_km(0);
	double ecef_y_km = ecef_coords_km(1);
	double ecef_z_km = ecef_coords_km(2);

	// Compute p and theta
	double p_km = std::sqrt(ecef_x_km * ecef_x_km + ecef_y_km * ecef_y_km);
	double theta = std::atan2(ecef_z_km * semi_major_axis_km, p_km * semi_minor_axis_km);

	// Compute sin(theta) and cos(theta) and their cubes
	double sin_theta = std::sin(theta);
	double cos_theta = std::cos(theta);
	double sin_theta_cubed = sin_theta * sin_theta * sin_theta;
	double cos_theta_cubed = cos_theta * cos_theta * cos_theta;

	// Latitude calculation
	double latitude = std::atan2(ecef_z_km + second_eccentricity_squared * semi_minor_axis_km * sin_theta_cubed,
									p_km - eccentricity_squared * semi_major_axis_km * cos_theta_cubed);

	// Longitude calculation
	double longitude = std::atan2(ecef_y_km, ecef_x_km);

	// Height calculation
	double v_km = semi_major_axis_km / std::sqrt(1.0 - eccentricity_squared * std::pow(std::sin(latitude), 2));
	double height_km = (p_km / std::cos(latitude)) - v_km;

	// Convert latitude and longitude to degrees
	double lat_degrees = latitude * (180.0 / M_PI);
	double lon_degrees = longitude * (180.0 / M_PI);

	// Store the result (latitude, longitude, height) in the geodetic coordinates matrix
	geodetic_coords_km(0) = lat_degrees;
	geodetic_coords_km(1) = lon_degrees;
	geodetic_coords_km(2) = height_km;

    return geodetic_coords_km;
}



/* ----------------------------------------------------------------------------
*
*                           function teme_ecef
*
* ----------------------------------------------------------------------------*/



// 	void teme_ecef
// 	(
// 		double rteme[3], double vteme[3], double ateme[3],
// 		MatrixLib::edirection direct,
// 		double recef[3], double vecef[3], double aecef[3],
// 		double ttt, double jdut1, double lod, double xp, double yp, int eqeterms
// 	)
// 	{
// 		double deg2rad, omega, gmstg, thetasa;
// 		//trans.resize(3);  // rows
// 		//for (std::vector< std::vector<double> >::iterator it = trans.begin(); it != trans.end(); ++it)
// 		//	it->resize(3);
// 		std::vector< std::vector<double> > st = std::vector< std::vector<double> >(3, std::vector<double>(3));
// 		std::vector< std::vector<double> > stdot = std::vector< std::vector<double> >(3, std::vector<double>(3));
// 		std::vector< std::vector<double> > temp = std::vector< std::vector<double> >(3, std::vector<double>(3));
// 		std::vector< std::vector<double> > tempmat = std::vector< std::vector<double> >(3, std::vector<double>(3));
// 		std::vector< std::vector<double> > pm, pmp, stp = std::vector< std::vector<double> >(3, std::vector<double>(3));
// 		double omegaearth[3], rpef[3], vpef[3], apef[3], omgxr[3], omgxomgxr[3],
// 			omgxv[3], tempvec1[3], tempvec[3], gmst, conv;

// 		deg2rad = pi / 180.0;
// 		conv = pi / (3600.0 * 180.0);

// 		// find omega from nutation theory
// 		omega = 125.04452222 + (-6962890.5390 *ttt + 7.455 *ttt*ttt + 0.008 *ttt*ttt*ttt) / 3600.0;
// 		omega = fmod(omega, 360.0) * deg2rad;

// 		// ------------------------find gmst--------------------------
// 		gmst = AstroLib::gstime(jdut1);

// 		// teme does not include the geometric terms here
// 		// after 1997, kinematic terms apply
// 		if ((jdut1 > 2450449.5) && (eqeterms > 0))
// 		{
// 			gmstg = gmst
// 				+ 0.00264 * conv * sin(omega)
// 				+ 0.000063 * conv * sin(2.0 *omega);
// 		}
// 		else
// 			gmstg = gmst;
// 		gmstg = fmod(gmstg, 2.0*pi);

// 		thetasa = earthrot * (1.0 - lod / 86400.0);
// 		omegaearth[0] = 0.0;
// 		omegaearth[1] = 0.0;
// 		omegaearth[2] = thetasa;

// 		st[0][0] = cos(gmstg);
// 		st[0][1] = -sin(gmstg);
// 		st[0][2] = 0.0;
// 		st[1][0] = sin(gmstg);
// 		st[1][1] = cos(gmstg);
// 		st[1][2] = 0.0;
// 		st[2][0] = 0.0;
// 		st[2][1] = 0.0;
// 		st[2][2] = 1.0;

// 		// compute sidereal time rate matrix
// 		stdot[0][0] = -omegaearth[2] * sin(gmstg);
// 		stdot[0][1] = -omegaearth[2] * cos(gmstg);
// 		stdot[0][2] = 0.0;
// 		stdot[1][0] = omegaearth[2] * cos(gmstg);
// 		stdot[1][1] = -omegaearth[2] * sin(gmstg);
// 		stdot[1][2] = 0.0;
// 		stdot[2][0] = 0.0;
// 		stdot[2][1] = 0.0;
// 		stdot[2][2] = 0.0;

// 		polarm(xp, yp, ttt, e80, pm);

// 		if (direct == MatrixLib::eTo)
// 		{
// 			MatrixLib::MatrixTranspose(pm, pmp);
// 			MatrixLib::MatrixTranspose(st, stp);

// 			MatrixLib::MatrixVectorMultiplication_double(stp, rteme, rpef);
// 			MatrixLib::MatrixVectorMultiplication_double(pmp, rpef, recef);

// 			MatrixLib::cross(omegaearth, rpef, omgxr);
// 			MatrixLib::MatrixVectorMultiplication_double(stp, vteme, tempvec1);
// 			MatrixLib::addvec(1.0, tempvec1, -1.0, omgxr, vpef);
// 			MatrixLib::MatrixVectorMultiplication_double(pmp, vpef, vecef);

// 			MatrixLib::addvec(1.0, tempvec1, -1.0, omgxr, vpef);
// 			MatrixLib::cross(omegaearth, vpef, omgxv);
// 			MatrixLib::cross(omegaearth, omgxr, omgxomgxr);
// 			MatrixLib::MatrixVectorMultiplication_double(stp, ateme, tempvec1);
// 			MatrixLib::addvec(1.0, tempvec1, -1.0, omgxomgxr, tempvec);
// 			MatrixLib::addvec(1.0, tempvec, -2.0, omgxv, apef);
// 			MatrixLib::MatrixVectorMultiplication_double(pmp, apef, aecef);
// 		}
// 		else
// 		{
// 			MatrixLib::MatrixVectorMultiplication_double(pm, recef, rpef);
// 			MatrixLib::MatrixVectorMultiplication_double(st, rpef, rteme);

// 			MatrixLib::MatrixVectorMultiplication_double(pm, vecef, vpef);
// 			MatrixLib::cross(omegaearth, rpef, omgxr);
// 			MatrixLib::addvec(1.0, vpef, 1.0, omgxr, tempvec1);
// 			MatrixLib::MatrixVectorMultiplication_double(st, tempvec1, vteme);

// 			MatrixLib::MatrixVectorMultiplication_double(pm, aecef, apef);
// 			MatrixLib::cross(omegaearth, omgxr, omgxomgxr);
// 			MatrixLib::cross(omegaearth, vpef, omgxv);
// 			MatrixLib::addvec(1.0, apef, 1.0, omgxomgxr, tempvec);
// 			MatrixLib::addvec(1.0, tempvec, 2.0, omgxv, tempvec1);
// 			MatrixLib::MatrixVectorMultiplication_double(st, tempvec1, ateme);
// 		}

// 		//fprintf(1, 'st gmst %11.8f ast %11.8f ome  %11.8f \n', gmst * 180 / pi, ast * 180 / pi, omegaearth * 180 / pi);

// 	}  // procedure teme_ecef




// /* ----------------------------------------------------------------------------
// *
// *                           function teme_eci
// *
// * ----------------------------------------------------------------------------*/

// 	void teme_eci
// 	(
// 		double rteme[3], double vteme[3], double ateme[3],
// 		MatrixLib::edirection direct,
// 		double rgcrf[3], double vgcrf[3], double agcrf[3],
// 		const iau80data &iau80arr, eOpt opt,
// 		double ttt, double ddpsi, double ddeps
// 	)
// 	{
// 		std::vector< std::vector<double> > prec, nut, temp, tempmat, nutp, precp, eqep;
// 		std::vector< std::vector<double> > eqe = std::vector< std::vector<double> >(3, std::vector<double>(3));
// 		double psia, wa, epsa, chia, deltapsi, deltaeps, trueeps, meaneps, omega, eqeg;

// 		precess(ttt, e80, psia, wa, epsa, chia, prec);
// 		nutation(ttt, ddpsi, ddeps, iau80arr, opt, deltapsi, deltaeps, trueeps, meaneps, omega, nut);

// 		// ------------------------find eqeg----------------------
// 		// rotate teme through just geometric terms
// 		eqeg = deltapsi * cos(meaneps);
// 		eqeg = fmod(eqeg, twopi);

// 		eqe[0][0] = cos(eqeg);
// 		eqe[0][1] = sin(eqeg);
// 		eqe[0][2] = 0.0;
// 		eqe[1][0] = -sin(eqeg);
// 		eqe[1][1] = cos(eqeg);
// 		eqe[1][2] = 0.0;
// 		eqe[2][0] = 0.0;
// 		eqe[2][1] = 0.0;
// 		eqe[2][2] = 1.0;

// 		if (direct == MatrixLib::eTo)
// 		{
// 			MatrixLib::MatrixTranspose(eqe, eqep);

// 			MatrixLib::MatrixMultiplication(nut, eqep, temp);
// 			MatrixLib::MatrixMultiplication(prec, temp, tempmat);

// 			MatrixLib::MatrixVectorMultiplication(tempmat, rteme, rgcrf);
// 			MatrixLib::MatrixVectorMultiplication(tempmat, vteme, vgcrf);
// 			MatrixLib::MatrixVectorMultiplication(tempmat, ateme, agcrf);
// 		}
// 		else
// 		{
// 			MatrixLib::MatrixTranspose(nut, nutp);
// 			MatrixLib::MatrixTranspose(prec, precp);

// 			MatrixLib::MatrixMultiplication(nutp, precp, temp);
// 			MatrixLib::MatrixMultiplication(eqe, temp, tempmat);

// 			MatrixLib::MatrixVectorMultiplication(tempmat, rgcrf, rteme);
// 			MatrixLib::MatrixVectorMultiplication(tempmat, vgcrf, vteme);
// 			MatrixLib::MatrixVectorMultiplication(tempmat, agcrf, ateme);
// 		}

// 	}  //  teme_eci

void jday
(
	int year, int mon, int day, int hr, int minute, double sec,
	double& jd, double& jdFrac
)
{
	jd = 367.0 * year -
		floor((7 * (year + floor((mon + 9) / 12.0))) * 0.25) +
		floor(275 * mon / 9.0) +
		day + 1721013.5;  // use - 678987.0 to go to mjd directly
	jdFrac = (sec + minute * 60.0 + hr * 3600.0) / 86400.0;

	// check that the day and fractional day are correct
	if (fabs(jdFrac) > 1.0)
	{
		double dtt = floor(jdFrac);
		jd = jd + dtt;
		jdFrac = jdFrac - dtt;
	}

	// - 0.5*sgn(100.0*year + mon - 190002.5) + 0.5;
} 

void readspw
(
	std::vector<spwdata> &spwarr,
	// std::string infilename,
	// char* infilename,
	double& jdspwstart, double& jdspwstartFrac
	// int& arr_len
)
	{
		    std::cout << "arr_lesdsdsdn------: " << std::endl;

	FILE *infile;
    // std::string infilename;

            char longstr[170];
            char str[9], blk[27];
            long int numrecsobs, numrecspred, i, year, mon, day;
            int filelen = 170;
            double jdd, jddFrac;

            spwarr.resize(spwsize);

            // ---- open files
    #ifdef _MSC_VER
            // infile = fopen(infilename.c_str(), "r");
    #else
            infile = fopen("../SW-Last5Years.txt", "r");
    #endif
            // find beginning of data
            i = 0;
            do
            {
                fgets(longstr, filelen, infile);
    #ifdef _MSC_VER
                strncpy_s(str, &longstr[13], 6);
    #else
                strncpy(str, &longstr[13], 6);
    #endif
                str[6] = '\0';
                i = i + 1;
            } while ((strncmp(str, "POINTS", 6) != 0) && (feof(infile) == 0));

            // ---- read number of data points
    #ifdef _MSC_VER
            sscanf_s(longstr, "%19c %5i ", blk, 19 * sizeof(char), &numrecsobs);
    #else
            sscanf(longstr, "%19c %5i ", blk, &numrecsobs);

            std::cout << "numrecsobs-----2: " << numrecsobs << "\n";
    #endif

            // ---- find epoch date
            fgets(longstr, filelen, infile);
            fgets(longstr, filelen, infile);
    #ifdef _MSC_VER
            sscanf_s(longstr, "%4i %3i %3i ", &year, &mon, &day);
    #else
            sscanf(longstr, "%4i %3i %3i ", &year, &mon, &day);
    #endif
            ASTROFUNCTIONS::jday(year, mon, day, 0, 0, 0.0, jdspwstart, jdspwstartFrac);
            ASTROFUNCTIONS::jday(year, mon, day, 0, 0, 0.0, jdspwstart, jdspwstartFrac);
            std::cout << "jdspwstart: " << jdspwstart << "\n";
            jdspwstart = jdspwstart;
        
            i = 0;
            // ---- first record is in the string above
    #ifdef _MSC_VER
            sscanf_s(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
                &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
                &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
                &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
                &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
                &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
                &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
                &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
    #else
            sscanf(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
                &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
                &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
                &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
                &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
                &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
                &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
                &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
    #endif
            ASTROFUNCTIONS::jday(spwarr[i].year, spwarr[i].mon, spwarr[i].day, 0, 0, 0.0, jdd, jddFrac);
            spwarr[i].mjd = int(jdd + jddFrac - 2400000.5);

            // ---- process observed records
            for (i = 1; i <= numrecsobs - 1; i++)
            {
                fgets(longstr, filelen, infile);
                // use d format for integers with leading 0's
                // use the scanf here in case extra fields are in spw data
    #ifdef _MSC_VER
                sscanf_s(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
                    &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
                    &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
                    &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
                    &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
                    &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
                    &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
                    &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
    #else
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

    #endif
                ASTROFUNCTIONS::jday(spwarr[i].year, spwarr[i].mon, spwarr[i].day, 0, 0, 0.0, jdd, jddFrac);
                spwarr[i].mjd = int(jdd + jddFrac - 2400000.5);
            }

            fgets(longstr, filelen, infile);
            fgets(longstr, filelen, infile);
            fgets(longstr, filelen, infile);
    #ifdef _MSC_VER
            sscanf_s(longstr, "%26c %5i ", blk, 26 * sizeof(char), &numrecspred);
    #else
            sscanf(longstr, "%26c %5i ", blk, &numrecspred);
    #endif
            fgets(longstr, filelen, infile);
    //		fgets(longstr, filelen, infile);

            // ---- process predicted records
            for (i = numrecsobs; i <= numrecsobs + numrecspred-1; i++)
            {
                fgets(longstr, filelen, infile);
                // use d format for integers with leading 0's
    #ifdef _MSC_VER
                sscanf_s(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
                    &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
                    &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
                    &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
                    &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
                    &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
                    &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
                    &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
    #else
                sscanf(longstr, "%4i %3d %3d %5i %3i %3i %3i %3i %3i %3i %3i %3i %3i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4i %4lf %2i %4i %6lf %2i %7lf %6lf %6lf %6lf %6lf \n",
                    &spwarr[i].year, &spwarr[i].mon, &spwarr[i].day, &spwarr[i].bsrn, &spwarr[i].nd,
                    &spwarr[i].kparr[0], &spwarr[i].kparr[1], &spwarr[i].kparr[2], &spwarr[i].kparr[3],
                    &spwarr[i].kparr[4], &spwarr[i].kparr[5], &spwarr[i].kparr[6], &spwarr[i].kparr[7], &spwarr[i].sumkp,
                    &spwarr[i].aparr[0], &spwarr[i].aparr[1], &spwarr[i].aparr[2], &spwarr[i].aparr[3],
                    &spwarr[i].aparr[4], &spwarr[i].aparr[5], &spwarr[i].aparr[6], &spwarr[i].aparr[7], &spwarr[i].avgap,
                    &spwarr[i].cp, &spwarr[i].c9, &spwarr[i].isn, &spwarr[i].adjf10, &spwarr[i].q,
                    &spwarr[i].adjctrf81, &spwarr[i].adjlstf81, &spwarr[i].obsf10, &spwarr[i].obsctrf81, &spwarr[i].obslstf81);
    #endif
                ASTROFUNCTIONS::jday(spwarr[i].year, spwarr[i].mon, spwarr[i].day, 0, 0, 0.0, jdd, jddFrac);
                spwarr[i].mjd = int(jdd + jddFrac - 2400000.5);
            }

            std::cout << "Size 1: " << spwarr.size() << ", i: " << i << "\n";

            // std::cout << "Size 2: " <<  << "\n";

            fclose(infile);



	}  // readspw


}