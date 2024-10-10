#ifndef _QOI_FUNCTIONS_h_
#define _QOI_FUNCTIONS_h_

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
    );
}


#endif