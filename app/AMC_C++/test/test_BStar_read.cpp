#include <iostream>
#include <fstream>
#include <string>
#include <cmath>

double get_Bstar_from_TLE(const std::string& fname) {
    std::ifstream file(fname);
    if (!file.is_open()) {
        std::cerr << "Error: Unable to open file " << fname << std::endl;
        return -1; 
    }

    std::string tline;
    std::getline(file, tline);
    file.close();

    if (tline.length() < 61) {
        std::cerr << "Error: TLE line too short" << std::endl;
        return -1; 
    }

    // Extract BStar components
    int BStar_sign = (tline[53] == '-') ? -1 : 1; 
    double BStar_term = std::stod("0." + tline.substr(54, 5));
    int BStar_exp_sign = (tline[59] == '-') ? -1 : 1;
    int BStar_exp = tline[60] - '0'; // Convert char to integer

    // Calculate BStar
    double BStar = BStar_sign * BStar_term * std::pow(10, BStar_exp_sign * BStar_exp);

    return BStar;
}

int main() {
    const std::string filename = "input_tle.txt";
    double bStar = get_Bstar_from_TLE(filename);

    std::cout << bStar << std::endl;
    return 0;
}
