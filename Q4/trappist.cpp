// trappist.cpp
// Q4(e): N-body simulation of the TRAPPIST-1 system (star + 7 planets)
// using RK4 in 2D.

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <list>
#include <string>
#include <valarray>
#include "cw2.hpp"
#include "Planet.hpp"
#include "System.hpp"

// Number of bodies (1 star + 7 planets) and their masses, accessible to rhs_NBody
const int NBODIES = 8;
static double masses[NBODIES];

// rhs for the N-body problem in 2D. State vector is 4*NBODIES long, holding
// (x_i, y_i, vx_i, vy_i) for each body i.
valarray<double> rhs_NBody(double /*t*/, const valarray<double>& yvec) {
    valarray<double> dydt(4 * NBODIES);

    for (int i = 0; i < NBODIES; i++) {
        double xi  = yvec[4 * i + 0];
        double yi  = yvec[4 * i + 1];
        double vxi = yvec[4 * i + 2];
        double vyi = yvec[4 * i + 3];

        dydt[4 * i + 0] = vxi;
        dydt[4 * i + 1] = vyi;

        double axi = 0.0;
        double ayi = 0.0;

        // Sum gravitational acceleration from every other body
        for (int j = 0; j < NBODIES; j++) {
            if (j == i) continue;
            double xj = yvec[4 * j + 0];
            double yj = yvec[4 * j + 1];
            double dx = xi - xj;
            double dy = yi - yj;
            double r = sqrt(dx * dx + dy * dy);
            if (r == 0.0) continue;
            double r3 = r * r * r;
            axi += -G_SI * masses[j] / r3 * dx;
            ayi += -G_SI * masses[j] / r3 * dy;
        }

        dydt[4 * i + 2] = axi;
        dydt[4 * i + 3] = ayi;
    }
    return dydt;
}

// rk4.cpp calls rhs(...) which we route to rhs_NBody for this question
valarray<double> rhs(double t, const valarray<double> yvec) {
    return rhs_NBody(t, yvec);
}

int main(int argc, char* argv[]) {
    if (argc != 3) {
        cerr << "Usage: " << argv[0] << " <h> <N>\n";
        return 1;
    }
    double h = atof(argv[1]);
    int N = atoi(argv[2]);
    if (h <= 0.0 || N <= 0) {
        cerr << "ERROR: h and N must be positive.\n";
        return 1;
    }

    // Planet data (parallel arrays)
    string pname[7] = {"TRAPPIST-1b", "TRAPPIST-1c", "TRAPPIST-1d", "TRAPPIST-1e",
                       "TRAPPIST-1f", "TRAPPIST-1g", "TRAPPIST-1h"};
    double pmass[7] = {M_1b, M_1c, M_1d, M_1e, M_1f, M_1g, M_1h};
    double porb[7]  = {OR_1b_AU, OR_1c_AU, OR_1d_AU, OR_1e_AU,
                       OR_1f_AU, OR_1g_AU, OR_1h_AU};

    const double PI = acos(-1.0);

    // Place each planet at radius r_i along an angle theta_i = 2*pi*i/7,
    // with circular-orbit velocity v_i = sqrt(G*M_star/r_i) tangent to the orbit.
    list<Planet> planets;
    for (int i = 0; i < 7; i++) {
        double theta = 2.0 * PI * (double)i / 7.0;
        double r = porb[i] * AU_IN_M;
        double v = sqrt(G_SI * M_1a / r);
        valarray<double> X = {r * cos(theta), r * sin(theta)};
        valarray<double> V = {-v * sin(theta), v * cos(theta)};
        planets.push_back(Planet(pname[i], pmass[i], 0.0, X, V));
    }

    System trappist("TRAPPIST-1", "TRAPPIST-1a",
                    M_1a, R_1a, T_1a, L_1a,
                    valarray<double>{0.0, 0.0},
                    valarray<double>{0.0, 0.0},
                    planets);

    // Build the masses array used by rhs_NBody: star first, then planets
    masses[0] = M_1a;
    int idx = 1;
    for (const Planet& p : trappist.planetList) {
        masses[idx] = p.mass;
        idx++;
    }

    // Build the full state vector y from the System: star at index 0, planets at 1..7
    valarray<double> y(4 * NBODIES);
    y[0] = trappist.star_X[0];
    y[1] = trappist.star_X[1];
    y[2] = trappist.star_V[0];
    y[3] = trappist.star_V[1];
    idx = 1;
    for (const Planet& p : trappist.planetList) {
        y[4 * idx + 0] = p.X[0];
        y[4 * idx + 1] = p.X[1];
        y[4 * idx + 2] = p.V[0];
        y[4 * idx + 3] = p.V[1];
        idx++;
    }

    double t = 0.0;
    ofstream fout("trappist.dat");
    if (!fout) {
        cerr << "ERROR: could not open trappist.dat for writing.\n";
        return 1;
    }

    // columns: t then pairs (x_i, y_i) for star, 1b, 1c, 1d, 1e, 1f, 1g, 1h
    fout << t;
    for (int i = 0; i < NBODIES; i++) {
        fout << " " << y[4 * i + 0] << " " << y[4 * i + 1];
    }
    fout << "\n";

    for (int step = 0; step < N; step++) {
        y = RungeKutta4(t, y, h, t + h);
        t += h;
        fout << t;
        for (int i = 0; i < NBODIES; i++) {
            fout << " " << y[4 * i + 0] << " " << y[4 * i + 1];
        }
        fout << "\n";
    }
    fout.close();

    // Update the System with the final state, then print it for the report
    trappist.star_X = {y[0], y[1]};
    trappist.star_V = {y[2], y[3]};

    list<Planet>::iterator it = trappist.planetList.begin();
    for (int i = 1; i < NBODIES && it != trappist.planetList.end(); i++) {
        it->X = valarray<double>{y[4 * i + 0], y[4 * i + 1]};
        it->V = valarray<double>{y[4 * i + 2], y[4 * i + 3]};
        ++it;
    }

    cout << "Done. Output written to trappist.dat\n\n";
    trappist.printInfo();
    return 0;
}