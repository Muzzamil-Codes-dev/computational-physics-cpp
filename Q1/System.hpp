#ifndef SYSTEM_HPP_
#define SYSTEM_HPP_

#include <cmath>
#include <iostream>
#include <list>
#include <string>
#include <valarray>

#include "Planet.hpp"
#include "cw2.hpp"

class System {
public:
    std::string name;
    std::string star_name;
    double star_mass;
    double star_radius;
    double star_temp;
    double star_luminosity;
    std::valarray<double> star_X;
    std::valarray<double> star_V;
    std::list<Planet> planetList;

    System(const std::string& name,
           const std::string& star_name,
           double star_mass,
           double star_radius,
           double star_temp,
           double star_luminosity,
           const std::valarray<double>& star_X,
           const std::valarray<double>& star_V,
           const std::list<Planet>& planetList = std::list<Planet>())
        : name(name),
          star_name(star_name),
          star_mass(star_mass),
          star_radius(star_radius),
          star_temp(star_temp),
          star_luminosity(star_luminosity),
          star_X(star_X),
          star_V(star_V),
          planetList(planetList) {}

    void printInfo() const {
        std::cout << "System: " << name << '\n';
        std::cout << "  Star: " << star_name << '\n';
        std::cout << "    mass        = " << star_mass << " kg\n";
        std::cout << "    radius      = " << star_radius << " m\n";
        std::cout << "    temperature = " << star_temp << " K\n";
        std::cout << "    luminosity  = " << star_luminosity << " L_sun\n";

        std::cout << "    position = (";
        for (std::size_t i = 0; i < star_X.size(); ++i) {
            std::cout << star_X[i];
            if (i + 1 < star_X.size()) {
                std::cout << ", ";
            }
        }
        std::cout << ") m\n";

        std::cout << "    velocity = (";
        for (std::size_t i = 0; i < star_V.size(); ++i) {
            std::cout << star_V[i];
            if (i + 1 < star_V.size()) {
                std::cout << ", ";
            }
        }
        std::cout << ") m/s\n";

        std::cout << "  Planets (" << planetList.size() << "):\n";
        for (const Planet& p : planetList) {
            p.printInfo();
        }
    }

    std::valarray<double> get_barycenter_position() const {
        std::valarray<double> numerator(0.0, star_X.size());
        double denominator = 0.0;

        numerator += star_mass * star_X;
        denominator += star_mass;

        for (const Planet& p : planetList) {
            numerator += p.mass * p.X;
            denominator += p.mass;
        }

        return numerator / denominator;
    }

    std::valarray<double> get_barycenter_velocity() const {
        std::valarray<double> numerator(0.0, star_V.size());
        double denominator = 0.0;

        numerator += star_mass * star_V;
        denominator += star_mass;

        for (const Planet& p : planetList) {
            numerator += p.mass * p.V;
            denominator += p.mass;
        }

        return numerator / denominator;
    }

    std::valarray<double> gravity_at_point(const std::valarray<double>& x) const {
        std::valarray<double> g(0.0, x.size());

        std::valarray<double> d_star = star_X - x;
        double r_star = std::sqrt((d_star * d_star).sum());
        if (r_star != 0.0) {
            g += (G_SI * star_mass / (r_star * r_star * r_star)) * d_star;
        }

        for (const Planet& p : planetList) {
            g += p.gravity_at_point(x);
        }

        return g;
    }
};

#endif // SYSTEM_HPP_