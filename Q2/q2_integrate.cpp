// q2_integrate.cpp
#include <cmath>
#include <iomanip>
#include <iostream>
#include <valarray>

#include "cw2.hpp"

std::valarray<double> trapz_coeffs(int N, double h) {
    std::valarray<double> ci(1.0, N + 1);

    ci[0] = 0.5;
    ci[N] = 0.5;

    return h * ci;
}

double nintegrate1D(std::valarray<double> fi, double h, int NCpoints) {
    std::size_t N = fi.size() - 1;

    std::valarray<double> ci(N + 1);

    switch (NCpoints) {
        case 2:
            ci = trapz_coeffs(static_cast<int>(N), h);
            break;

        default:
            std::cerr << "Newton-Cotes " << NCpoints
                      << "-point formula not available.\n";
            return -1.0;
    }

    return (ci * fi).sum();
}

int main() {
    const int N = 8;
    const int Npts = N + 1;

    const double h = R_GAS_GIANT / N;
    const double PI = std::acos(-1.0);

    std::valarray<double> fi(Npts);

    for (int i = 0; i < Npts; ++i) {
        double r = r_arr_frac[i] * R_GAS_GIANT;
        double rho = rho_arr_SI[i];

        fi[i] = 4.0 * PI * r * r * rho;
    }

    double Mp = nintegrate1D(fi, h, 2);

    if (Mp < 0.0) {
        return 1;
    }

    std::cout << "Gas giant mass from composite trapezoid rule (N = "
              << N << "):\n";

    std::cout << std::scientific << std::setprecision(5);

    std::cout << "h = " << h << " m\n";
    std::cout << "M_p = " << Mp << " kg\n";
    std::cout << "Expected global accuracy: O(h^2)\n";

    return 0;
}