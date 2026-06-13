// q3.cpp
#include <cmath>
#include <iomanip>
#include <iostream>
#include <list>

#include "cw2.hpp"
#include "Planet.hpp"
#include "System.hpp"

double d_HZ_inner(double starLum, double starTemp, double planetMass) {
    double dT = starTemp - 5780.0;
    double Mp = planetMass / M_EARTH;
    double mass_factor = std::pow(Mp, 0.1);

    double S = d_inner_coeffs[0];
    double poly = d_inner_coeffs[1] * dT
                + d_inner_coeffs[2] * dT * dT
                + d_inner_coeffs[3] * dT * dT * dT
                + d_inner_coeffs[4] * dT * dT * dT * dT;

    return std::sqrt(starLum / (S + poly * mass_factor));
}

double d_HZ_outer(double starLum, double starTemp, double planetMass) {
    double dT = starTemp - 5780.0;
    double Mp = planetMass / M_EARTH;
    double mass_factor = std::pow(Mp, 0.1);

    double S = d_outer_coeffs[0];
    double poly = d_outer_coeffs[1] * dT
                + d_outer_coeffs[2] * dT * dT
                + d_outer_coeffs[3] * dT * dT * dT
                + d_outer_coeffs[4] * dT * dT * dT * dT;

    return std::sqrt(starLum / (S + poly * mass_factor));
}

bool is_habitable(double starLum, double starTemp,
                  double planetMass, double orbitalRadius) {
    double inner = d_HZ_inner(starLum, starTemp, planetMass);
    double outer = d_HZ_outer(starLum, starTemp, planetMass);
    double r_AU = orbitalRadius / AU_IN_M;
    return (r_AU >= inner && r_AU <= outer);
}

int main() {
    std::list<Planet> planets = {
        Planet("TRAPPIST-1b", M_1b, 0.0, std::valarray<double>{OR_1b_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0}),
        Planet("TRAPPIST-1c", M_1c, 0.0, std::valarray<double>{OR_1c_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0}),
        Planet("TRAPPIST-1d", M_1d, 0.0, std::valarray<double>{OR_1d_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0}),
        Planet("TRAPPIST-1e", M_1e, 0.0, std::valarray<double>{OR_1e_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0}),
        Planet("TRAPPIST-1f", M_1f, 0.0, std::valarray<double>{OR_1f_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0}),
        Planet("TRAPPIST-1g", M_1g, 0.0, std::valarray<double>{OR_1g_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0}),
        Planet("TRAPPIST-1h", M_1h, 0.0, std::valarray<double>{OR_1h_AU * AU_IN_M, 0.0}, std::valarray<double>{0.0, 0.0})
    };

    System trappist("TRAPPIST-1", "TRAPPIST-1a",
                    M_1a, R_1a, T_1a, L_1a,
                    std::valarray<double>{0.0, 0.0},
                    std::valarray<double>{0.0, 0.0},
                    planets);

    std::cout << std::fixed << std::setprecision(4);
    std::cout << "Planet      Orbital radius (AU)   HZ inner (AU)   HZ outer (AU)   Habitable?\n";
    std::cout << std::string(85, '-') << '\n';

    for (const Planet& p : trappist.planetList) {
        double r_AU = p.X[0] / AU_IN_M;
        double inner = d_HZ_inner(trappist.star_luminosity, trappist.star_temp, p.mass);
        double outer = d_HZ_outer(trappist.star_luminosity, trappist.star_temp, p.mass);
        bool hab = (r_AU >= inner && r_AU <= outer);

        std::cout << std::setw(12) << std::left << p.name
                  << std::setw(22) << std::right << r_AU
                  << std::setw(16) << std::right << inner
                  << std::setw(16) << std::right << outer
                  << std::setw(12) << std::right << (hab ? "Yes" : "No") << '\n';
    }

    return 0;
}