#include <vector>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>

#include "MatrixOperations.h"


namespace MatrixLib
{

    /**********************************************************************/
    /*                                                                    */
    /*                      Routine Matrix Transpose                      */
    /*                                                                    */
    /**********************************************************************/

    void MatrixTranspose
	(
		const std::vector< std::vector<double>>& input,
		std::vector< std::vector<double>>& output
	
	)
    {
        using namespace boost::numeric::ublas;

        // Get the size of the input matrix
        std::size_t rows = input.size();
        std::size_t cols = input[0].size();

        // Create a Boost uBLAS matrix from the input std::vector
        matrix<double> mat(rows, cols);
        for (std::size_t i = 0; i < rows; ++i) {
            for (std::size_t j = 0; j < cols; ++j) {
                mat(i, j) = input[i][j];
            }
        }


        // Transpose the matrix
        matrix<double> mat_transposed = trans(mat);

        output.resize(cols);
        for (std::size_t i = 0; i < cols; ++i) {
            output[i].resize(rows);
        }   

        for (std::size_t i = 0; i < cols; ++i) {
            for (std::size_t j = 0; j < rows; ++j) {
               output[i][j] = mat_transposed(i, j);
          }
        }

    }


    /**********************************************************************/
    /*                                                                    */
    /*                    Routine Matrix Multiplication                   */
    /*                                                                    */
    /**********************************************************************/

    void MatrixMultiplication
    (
        const std::vector<std::vector<double>>& matA,
        const std::vector<std::vector<double>>& matB,
        std::vector<std::vector<double>>& result
    ) 
    {
        // Get the size of matrices
        std::size_t rowsA = matA.size();
        std::size_t colsA = matA[0].size();
        std::size_t rowsB = matB.size();
        std::size_t colsB = matB[0].size();

        // Ensure matrices can be multiplied
        if (colsA != rowsB || rowsA > 10 || colsB > 10) {
            throw std::invalid_argument("Matrices have incompatible dimensions or exceed 10x10.");
        }

        // Resize the result matrix to be rowsA x colsB
        result.resize(rowsA, std::vector<double>(colsB, 0.0));

        // Perform matrix multiplication
        for (std::size_t i = 0; i < rowsA; ++i) {
            for (std::size_t j = 0; j < colsB; ++j) {
                for (std::size_t k = 0; k < colsA; ++k) {
                    result[i][j] += matA[i][k] * matB[k][j];
                }
            }
        }
    }


    /**********************************************************************/
    /*                                                                    */
    /*                 Routine Matrix Vector Multiplication               */
    /*                                                                    */
    /**********************************************************************/

    void MatrixVectorMultiplication
    (
        const std::vector<std::vector<double>>& matA,
        std::vector<double>& vecB,
        std::vector<double>& result
    ) 
    {
        if (matA.size() != 3 || matA[0].size() != 3 || vecB.size() != 3) {
            throw std::invalid_argument("Matrices must be 3x3 and Vector must be 3x1.");
        }

        result.resize(3, 0);

        for (std::size_t i = 0; i < 3; ++i) {
            result[i] = 0;
            for (std::size_t j = 0; j < 3; ++j) {
                result[i] += matA[i][j] * vecB[j];
            }
        }
    }

    void MatrixVectorMultiplication_double
    (
        const std::vector<std::vector<double>>& matA,
        const double vecB[3],
        double result[3]
    ) 
    {
        // Ensure matA is 3x3
        if (matA.size() != 3 || matA[0].size() != 3) {
            throw std::invalid_argument("Matrix must be 3x3.");
        }

        // Perform matrix-vector multiplication
        for (std::size_t i = 0; i < 3; ++i) {
            result[i] = 0.0;
            for (std::size_t j = 0; j < 3; ++j) {
                result[i] += matA[i][j] * vecB[j];
            }
        }
    }


    void RotationX
	(
		double xval,
		std::vector< std::vector<double> > &outmat
	)
	{
		outmat.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = outmat.begin(); it != outmat.end(); ++it)
			it->resize(3);
		double c, s;
		c = cos(xval);
		s = sin(xval);

		outmat[0][0] = 1.0;
		outmat[0][1] = 0.0;
		outmat[0][2] = 0.0;

		outmat[1][0] = 0.0;
		outmat[1][1] = c;
		outmat[1][2] = s;

		outmat[2][0] = 0.0;
		outmat[2][1] = -s;
		outmat[2][2] = c;
	} 


	void RotationY
	(
		double xval,
		std::vector< std::vector<double> > &outmat
	)
	{
		outmat.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = outmat.begin(); it != outmat.end(); ++it)
			it->resize(3);
		double c, s;
		c = cos(xval);
		s = sin(xval);

		outmat[0][0] = c;
		outmat[0][1] = 0.0;
		outmat[0][2] = -s;

		outmat[1][0] = 0.0;
		outmat[1][1] = 1.0;
		outmat[1][2] = 0.0;

		outmat[2][0] = s;
		outmat[2][1] = 0.0;
		outmat[2][2] = c;
	} 

	void RotationZ
	(
		double xval,
		std::vector< std::vector<double> > &outmat
	)
	{
		outmat.resize(3);  // rows
		for (std::vector< std::vector<double> >::iterator it = outmat.begin(); it != outmat.end(); ++it)
			it->resize(3);
		double c, s;
		c = cos(xval);
		s = sin(xval);

		outmat[0][0] = c;
		outmat[0][1] = s;
		outmat[0][2] = 0.0;

		outmat[1][0] = -s;
		outmat[1][1] = c;
		outmat[1][2] = 0.0;

		outmat[2][0] = 0.0;
		outmat[2][1] = 0.0;
		outmat[2][2] = 1.0;
	}


    void    cross
	(
		double vec1[3], double vec2[3], double outvec[3]
	)
	{
		outvec[0] = vec1[1] * vec2[2] - vec1[2] * vec2[1];
		outvec[1] = vec1[2] * vec2[0] - vec1[0] * vec2[2];
		outvec[2] = vec1[0] * vec2[1] - vec1[1] * vec2[0];
	}


    void    addvec
	(
		double a1, double vec1[3],
		double a2, double vec2[3],
		double vec3[3]
	)
	{
		int row;

		for (row = 0; row <= 2; row++)
		{
			vec3[row] = 0.0;
			vec3[row] = a1 * vec1[row] + a2 * vec2[row];
		}
	}  // addvec




    // template<typename T>
    std::vector<double> linspace
    (
        double start_in, double end_in, 
        int num_in
    )
    {

        std::vector<double> linspaced;

        if (num_in == 0) { return linspaced; }
        if (num_in == 1) 
            {
                linspaced.push_back(start_in);
                return linspaced;
            }

        double delta = (end_in - start_in) / (num_in - 1);

        for(int i = 0; i < num_in - 1; ++i)
            {
                linspaced.push_back(start_in + delta * i);
            }
        linspaced.push_back(end_in); // I want to ensure that start and end
                                    // are exactly the same as the input
        return linspaced;
    }


//------------End----------
}

