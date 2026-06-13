#ifndef PLANET_HPP_
#define PLANET_HPP_

#include <cmath>
#include <iostream>
#include <string>
#include <valarray>

class Planet {
public:
    std::string name;
    double mass;
    double radius;
    std::valarray<double> X;
    std::valarray<double> V;

    Planet(const std::string& name,
           double mass,
           double radius,
           const std::valarray<double>& X,
           const std::valarray<double>& V)
        : name(name), mass(mass), radius(radius), X(X), V(V) {}

    void printInfo() const {
        std::cout << "Planet: " << name << '\n';
        std::cout << "  mass   = " << mass << " kg\n";
        std::cout << "  radius = " << radius << " m\n";

        std::cout << "  X = (";
        for (std::size_t i = 0; i < X.size(); ++i) {
            std::cout << X[i];
            if (i + 1 < X.size()) {
                std::cout << ", ";
            }
        }
        std::cout << ")\n";

        std::cout << "  V = (";
        for (std::size_t i = 0; i < V.size(); ++i) {
            std::cout << V[i];
            if (i + 1 < V.size()) {
                std::cout << ", ";
            }
        }
        std::cout << ")\n";
    }

    double distance_to_point(const std::valarray<double>& x) const {
        std::valarray<double> d = X - x;
        return std::sqrt((d * d).sum());
    }

    std::valarray<double> gravity_at_point(const std::valarray<double>& x) const {
        static constexpr double G = 6.6743e-11;
        std::valarray<double> d = X - x;
        double r = std::sqrt((d * d).sum());

        if (r == 0.0) {
            return std::valarray<double>(0.0, X.size());
        }

        return (G * mass / (r * r * r)) * d;
    }
};

#endif // PLANET_HPP_