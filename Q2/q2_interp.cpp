// q2_interp.cpp
#include <fstream>
#include <iomanip>
#include <iostream>
#include <valarray>
#include "cw2.hpp"

// Build Newton divided-difference coefficients
std::valarray<double> interp_coeffs(const std::valarray<double>& xi,
                                    const std::valarray<double>& yi) {
    std::size_t n = xi.size();

    std::valarray<double> dd = yi;
    std::valarray<double> coeffs(n);

    coeffs[0] = dd[0];

    for (std::size_t j = 1; j < n; ++j) {
        for (std::size_t i = 0; i < n - j; ++i) {
            double denom = xi[i + j] - xi[i];
            dd[i] = (dd[i + 1] - dd[i]) / denom;
        }
        coeffs[j] = dd[0];
    }

    return coeffs;
}

// Evaluate Newton polynomial using Horner form
double poly_eval(const std::valarray<double>& coeffs,
                 const std::valarray<double>& xi,
                 double x) {
    std::size_t n = coeffs.size();

    double result = coeffs[n - 1];

    for (int i = static_cast<int>(n) - 2; i >= 0; --i) {
        result = result * (x - xi[i]) + coeffs[i];
    }

    return result;
}

int main() {
    const std::size_t n = 9;

    std::valarray<double> xi(n);
    std::valarray<double> yi(n);

    for (std::size_t i = 0; i < n; ++i) {
        xi[i] = r_arr_frac[i] * R_GAS_GIANT;
        yi[i] = rho_arr_SI[i];
    }

    std::valarray<double> coeffs = interp_coeffs(xi, yi);

    std::cout << "Newton interpolation coefficients for rho(r):\n";
    std::cout << std::scientific << std::setprecision(6);

    for (std::size_t i = 0; i < n; ++i) {
        std::cout << "c[" << i << "] = " << coeffs[i] << '\n';
    }

    const double r_eval = 1.0e7;
    const double rho_eval = poly_eval(coeffs, xi, r_eval);

    std::cout << "\nDensity at r = " << r_eval << " m:\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "rho(r) = " << rho_eval << " kg/m^3\n";

    std::ofstream fout("r_rho.dat");

    if (!fout) {
        std::cerr << "ERROR: could not open r_rho.dat for writing.\n";
        return 1;
    }

    fout << std::scientific << std::setprecision(8);

    const int ngrid = 101;
    const double h = R_GAS_GIANT / (ngrid - 1);

    for (int i = 0; i < ngrid; ++i) {
        double r = i * h;
        double rho = poly_eval(coeffs, xi, r);
        fout << r << " " << rho << '\n';
    }

    fout.close();

    std::cout << "\nWrote 101 points to r_rho.dat\n";

    return 0;
}