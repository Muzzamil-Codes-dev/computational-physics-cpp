// q2_romberg.cpp
#include <cmath>
#include <iomanip>
#include <iostream>

#include "cw2.hpp"  

double f_i(int i) {
    const double pi = std::acos(-1.0);
    double r = r_arr_frac[i] * R_GAS_GIANT;
    double rho = rho_arr_SI[i];
    return 4.0 * pi * r * r * rho;
}

double trapz_level(int level) {
    int N = 1 << level;
    double h = R_GAS_GIANT / static_cast<double>(N);
    int step = 8 / N;

    double sum = 0.5 * (f_i(0) + f_i(8));
    for (int i = step; i < 8; i += step) {
        sum += f_i(i);
    }

    return h * sum;
}

int main() {
    const int NROM = 4;
    double R[NROM][NROM] = {};

    for (int i = 0; i < NROM; ++i) {
        R[i][0] = trapz_level(i);
    }

    for (int j = 1; j < NROM; ++j) {
        for (int i = j; i < NROM; ++i) {
            double factor = std::pow(4.0, j);
            R[i][j] = R[i][j - 1] + (R[i][j - 1] - R[i - 1][j - 1]) / (factor - 1.0);
        }
    }

    std::cout << "i"
              << std::setw(16) << "R_i,0"
              << std::setw(16) << "R_i,1"
              << std::setw(16) << "R_i,2"
              << std::setw(16) << "R_i,3" << '\n';

    for (int i = 0; i < NROM; ++i) {
        std::cout << i;
        for (int j = 0; j < NROM; ++j) {
            if (j <= i) {
                std::cout << std::setw(16) << std::scientific << std::setprecision(5) << R[i][j];
            } else {
                std::cout << std::setw(16) << "";
            }
        }
        std::cout << '\n';
    }

    std::cout << "\nBest estimate: R_3,3 = "
              << std::scientific << std::setprecision(5)
              << R[3][3] << " kg\n";

    std::cout << "Expected order: trapezoid starts at O(h^2), and each Romberg column increases the order by 2.\n";
    std::cout << "So R_i,j has error O(h^(2j+2)); in particular, R_3,3 is O(h^8).\n";

    return 0;
}