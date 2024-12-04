#include "QoI_Functions.h"
#include <iostream>

#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/matrix.hpp>


using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;


namespace QoI_Def
{
    ublas::vector<double> QoI_Func
    (
        const ublas::matrix<double>& Init_Ensamble,
        const double* rI
    )
    {
        int row_IE = Init_Ensamble.size1();
        int col_IE = Init_Ensamble.size2();

        // std::cout << "row_IE: " << row_IE << std::endl;
        // std::cout << "col_IE: " << col_IE << std::endl;

        // std::cout << "rx: " << rI[0] << std::endl;
        // std::cout << "ry: " << rI[1] << std::endl;
        // std::cout << "rz: " << rI[2] << std::endl;

        vector<double> QoI_r(row_IE);

        for (size_t i = 0; i < row_IE; ++i) {
            double distance = 0.0;
            // for (std::size_t j = 0; j < vec.size(); ++j) {
            distance = std::pow(Init_Ensamble(i,0) - rI[0], 2) + std::pow(Init_Ensamble(i,1) - rI[1], 2) + std::pow(Init_Ensamble(i,2) - rI[2], 2);
            // }
            QoI_r(i) = std::sqrt(distance);
        }

        return QoI_r;
    }
}