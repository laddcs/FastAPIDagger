#ifndef PLOTTING_H
#define PLOTTING_H
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <vector>

using namespace boost::numeric::ublas;
namespace ublas = boost::numeric::ublas;



namespace PlotData
{

    ublas::vector<double> calculate_centroid(const ublas::matrix<double>& points);

    ublas::matrix<double> calculate_covariance_matrix(const ublas::matrix<double>& points, const ublas::vector<double>& centroid);

    std::pair<double, double> calculate_ellipse_axes(const ublas::matrix<double>& covariance);

    double calculate_ellipse_angle(const ublas::matrix<double>& covariance);

    void plot_points_with_ellipse(const ublas::matrix<double>& points, const ublas::vector<double>& centroid, const ublas::matrix<double>& covariance, const std::string& filename); 

    // std::vector<Point> dbscan(const std::vector<Point>& points, double eps, int min_samples);

    void plot_lat_lon_confidence(const ublas::matrix<double>& ecef_points);

}


#endif 
