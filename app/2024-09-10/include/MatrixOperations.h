#ifndef _MatrixOperations_h_
#define _MatrixOperations_h_

#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <vector>

namespace MatrixLib
{

    /**********************************************************************/
    /*                      Routine Matrix Transpose                      */
    /**********************************************************************/
    void MatrixTranspose
    (
        const std::vector<std::vector<double>>& input,
        std::vector<std::vector<double>>& output
    );


    /**********************************************************************/
    /*                    Routine Matrix Multiplication                   */
    /**********************************************************************/

    void MatrixMultiplication
    (
        const std::vector<std::vector<double>>& matA,
        const std::vector<std::vector<double>>& matB,
        std::vector<std::vector<double>>& result
    );


    /**********************************************************************/
    /*                 Routine Matrix Vector Multiplication               */
    /**********************************************************************/

    void MatrixVectorMultiplication
    (
        const std::vector<std::vector<double>>& matA,
        std::vector<double>& vecB,
        std::vector<double>& result
    );

     void MatrixVectorMultiplication_double
    (
        const std::vector<std::vector<double>>& matA,
        const double vecB[3],
        double result[3]
    );

    void RotationX
	(
		double xval,
		std::vector< std::vector<double> > &outmat
	);
    void RotationY
	(
		double xval,
		std::vector< std::vector<double> > &outmat
	);
    void RotationZ
	(
		double xval,
		std::vector< std::vector<double> > &outmat
	); 


    void cross
	(
		double vec1[3], double vec2[3], double outvec[3]
	);

    void    addvec
	(
		double a1, double vec1[3],
		double a2, double vec2[3],
		double vec3[3]
	);

    // template<typename T>
    std::vector<double> linspace
    (
        double start_in, double end_in, 
        int num_in
    );


}

#endif
