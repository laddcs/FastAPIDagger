#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <cmath>
#include <iostream>
#include "Plotting.h"
#include "gnuplot-iostream.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include "Astro_Functions.h"



namespace ublas = boost::numeric::ublas;

namespace PlotData
{

    // Function to calculate the centroid of points
    ublas::vector<double> calculate_centroid(const ublas::matrix<double>& points) {
        ublas::vector<double> centroid(2);
        size_t n = points.size1(); // Number of points

        for (size_t i = 0; i < n; ++i) {
            centroid(0) += points(i, 0);
            centroid(1) += points(i, 1);
        }
        centroid /= n;
        return centroid;
    }

    // Function to calculate the covariance matrix of points
    ublas::matrix<double> calculate_covariance_matrix(const ublas::matrix<double>& points, const ublas::vector<double>& centroid) {
        size_t n = points.size1();
        // ublas::vector<double> centroid = calculate_centroid(points);
        //         std::cout << " ---- lat_lon_centroid --- " << centroid(0) << ", " << centroid(1) << std::endl;

        ublas::matrix<double> covariance(2, 2, 0.0);

        for (size_t i = 0; i < n; ++i) {
            ublas::vector<double> diff(2);
            diff(0) = points(i, 0) - centroid(0);
            diff(1) = points(i, 1) - centroid(1);
            covariance(0, 0) += diff(0) * diff(0);
            covariance(1, 1) += diff(1) * diff(1);
            covariance(0, 1) += diff(0) * diff(1);
            covariance(1, 0) += diff(0) * diff(1);
        }
        covariance /= n - 1;
        return covariance;
    }


    // void plot_points_with_ellipse(const ublas::matrix<double>& points, const ublas::vector<double>& centroid,
    //                               const ublas::matrix<double>& covariance, const std::string& filename) {
    //     Gnuplot gp;
    //     gp << "set title 'Lat-Lon Confidence Plot'\n";
    //     gp << "set xlabel 'Longitude'\n";
    //     gp << "set ylabel 'Latitude'\n";
    //     gp << "plot '-' with points title 'Points', '-' with lines title 'Ellipse'\n";

    //     // Plot the points
    //     for (size_t i = 0; i < points.size1(); ++i) {
    //         gp.send1d(std::make_pair(points(i, 0), points(i, 1)));
    //     }

    //     // Plot the ellipse
    //     double semi_major, semi_minor;
    //     std::tie(semi_major, semi_minor) = calculate_ellipse_parameters(covariance);
    //     double angle = std::atan2(covariance(1, 0), covariance(0, 0));

    //     std::vector<std::pair<double, double>> ellipse_points;
    //     for (double theta = 0; theta < 2 * M_PI; theta += 0.01) {
    //         double x = centroid(0) + semi_major * std::cos(theta) * std::cos(angle) -
    //                    semi_minor * std::sin(theta) * std::sin(angle);
    //         double y = centroid(1) + semi_major * std::cos(theta) * std::sin(angle) +
    //                    semi_minor * std::sin(theta) * std::cos(angle);
    //         ellipse_points.push_back(std::make_pair(x, y));
    //     }
    //     gp.send1d(ellipse_points);
    // }




    // Function to calculate eigenvalues (lambda1, lambda2) for ellipse axes
    std::pair<double, double> calculate_ellipse_axes(const ublas::matrix<double>& covariance) {
        double a = covariance(0, 0);
        double b = covariance(0, 1);
        double c = covariance(1, 1);

        double term1 = (a + c) / 2.0;
        double term2 = std::sqrt(4 * b * b + (a - c) * (a - c)) / 2.0;

        double lambda1 = term1 + term2;
        double lambda2 = term1 - term2;

        return std::make_pair(lambda1, lambda2);
    }

    // Function to calculate the angle of the ellipse
    double calculate_ellipse_angle(const ublas::matrix<double>& covariance) {
        double a = covariance(0, 0);
        double b = covariance(0, 1);
        double c = covariance(1, 1);

        double theta = 0.5 * std::atan2(2 * b, a - c);
        return theta;
    }

    // Function to plot the data points and the confidence ellipse using Gnuplot
    // void plot_points_with_ellipse(const ublas::matrix<double>& points, const ublas::vector<double>& centroid,
    //                             const ublas::matrix<double>& covariance) {
    //     Gnuplot gp;
    //     gp << "set title 'Lat-Lon Confidence Ellipse'\n";
    //     gp << "set xlabel 'Longitude'\n";
    //     gp << "set ylabel 'Latitude'\n";
    //     gp << "plot '-' with points title 'Points', '-' with lines title 'Confidence Ellipse'\n";

    //     // Plot the data points
    //     std::vector<std::pair<double, double>> point_data;
    //     for (size_t i = 0; i < points.size1(); ++i) {
    //         point_data.push_back(std::make_pair(points(i, 1), points(i, 0)));
    //     }
    //     gp.send1d(point_data);

    //     // Plot the ellipse
    //     std::pair<double, double> axes = calculate_ellipse_axes(covariance);
    //     double angle = calculate_ellipse_angle(covariance);
    //     double semi_major = std::sqrt(axes.first);
    //     double semi_minor = std::sqrt(axes.second);

    //     std::vector<std::pair<double, double>> ellipse_data;
    //     for (double theta = 0; theta < 2 * M_PI; theta += 0.01) {
    //         double x = centroid(0) + semi_major * std::cos(theta) * std::cos(angle) - semi_minor * std::sin(theta) * std::sin(angle);
    //         double y = centroid(1) + semi_major * std::cos(theta) * std::sin(angle) + semi_minor * std::sin(theta) * std::cos(angle);
    //                 // std::cout << " ---- xy --- " << x << ", " << y << std::endl;

    //         ellipse_data.push_back(std::make_pair(x, y));
    //     }
    //     gp.send1d(ellipse_data);
    // }


    void plot_points_with_ellipse(const ublas::matrix<double>& points, const ublas::vector<double>& centroid, 
                              const ublas::matrix<double>& covariance) {
    Gnuplot gp;
    
    // Set up the plot
    gp << "set title 'Lat-Lon Confidence Ellipse'\n";
    gp << "set xlabel 'Longitude'\n";
    gp << "set ylabel 'Latitude'\n";
    
    // Prepare Gnuplot commands to plot both datasets
    gp << "plot '-' with points pointtype 7 title 'Points', '-' with lines notitle lw 2\n";

   // Prepare point data (longitude, latitude)
    std::vector<std::pair<double, double>> point_data;
    for (size_t i = 0; i < points.size1(); ++i) {
        point_data.push_back(std::make_pair(points(i, 1), points(i, 0)));  // (longitude, latitude)
    }

    // Send point data to Gnuplot
    gp.send1d(point_data);

    // Prepare ellipse data
    std::pair<double, double> axes = calculate_ellipse_axes(covariance);
    double angle = calculate_ellipse_angle(covariance);
    double semi_major = std::sqrt(axes.first);
    double semi_minor = std::sqrt(axes.second);

    std::vector<std::pair<double, double>> ellipse_data;
    for (double theta = 0; theta <= 2 * M_PI; theta += 0.01) {  // Ensure the ellipse is closed
        double x = centroid(0) + semi_major * std::cos(theta) * std::cos(angle) - semi_minor * std::sin(theta) * std::sin(angle);
        double y = centroid(1) + semi_major * std::cos(theta) * std::sin(angle) + semi_minor * std::sin(theta) * std::cos(angle);
        ellipse_data.push_back(std::make_pair(y, x));
        std::cout << " ---- xy --- " << x << ", " << y << std::endl;
    }

    // Send ellipse data to Gnuplot
    gp.send1d(ellipse_data);

    
}




    // #include <vector>
    // #include <cmath>
    // #include <algorithm>

    // // Structure to hold a point's data
    // struct Point {
    //     double x, y;
    //     int clusterID;
    // };

    // // Calculate Euclidean distance between two points
    // double euclidean_distance(const Point& p1, const Point& p2) {
    //     return std::sqrt(std::pow(p1.x - p2.x, 2) + std::pow(p1.y - p2.y, 2));
    // }

    // // Perform DBSCAN clustering
    // std::vector<Point> dbscan(const std::vector<Point>& points, double eps, int min_samples) {
    //     std::vector<Point> clustered_points = points;

    //     for (Point& point : clustered_points) {
    //         if (point.clusterID != -1) continue;

    //         // Find all neighbors within eps distance
    //         std::vector<Point*> neighbors;
    //         for (Point& neighbor : clustered_points) {
    //             if (euclidean_distance(point, neighbor) <= eps) {
    //                 neighbors.push_back(&neighbor);
    //             }
    //         }

    //         if (neighbors.size() < min_samples) {
    //             point.clusterID = -1; // Mark as noise
    //             continue;
    //         }

    //         point.clusterID = clusterID++;

    //         // Expand the cluster
    //         for (Point* neighbor : neighbors) {
    //             if (neighbor->clusterID == -1) {
    //                 neighbor->clusterID = point.clusterID;
    //             }
    //         }
    //     }

    //     return clustered_points;
    // }





    void plot_lat_lon_confidence(const ublas::matrix<double>& ecef_points)
    {
        ublas::matrix<double> re_entry_lat_lon = ASTROFUNCTIONS::ecef_to_geodetic(ecef_points);

        // std::cout << " --------re_entry_lat_lon SIZE inside func--------- " << re_entry_lat_lon.size1() << std::endl;
        // for (size_t j = 0; j < re_entry_lat_lon.size1(); j++)
        // {
        //     std::cout << j << ",  ---- " << ecef_points(j,0) << ", " << ecef_points(j,1) << ", " << ecef_points(j,2) << std::endl;
        //     std::cout << j << ",  ----------------------------------------------------------------------------------------------------- " << re_entry_lat_lon(j,0) << ", " << re_entry_lat_lon(j,1) << std::endl;
        // }


        ublas::vector<double> lat_lon_centroid = PlotData::calculate_centroid(re_entry_lat_lon);
        std::cout << " ---- lat_lon_centroid --- " << lat_lon_centroid(0) << ", " << lat_lon_centroid(1) << std::endl;

        ublas::matrix<double> covar_mat = PlotData::calculate_covariance_matrix(re_entry_lat_lon, lat_lon_centroid);
        std::cout << " ---- covar_mat size --- " << covar_mat.size1() << ", " << covar_mat.size2() << std::endl;
        std::cout << "[" << covar_mat(0,0) << ", " << covar_mat(0,1) << "\n " <<  covar_mat(1,0) << ", " << covar_mat(1,1) << std::endl;




        plot_points_with_ellipse(re_entry_lat_lon, lat_lon_centroid, covar_mat);
    }

}