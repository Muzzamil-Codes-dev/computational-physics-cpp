// q4.cpp
// Q4(a)(b)(c): two-body simulation of Sun + Earth using RK4.
//   For Q4(b) (10000 s, output every step):  ./q4 100 100
//   For Q4(c) (10^8 s, output every 10000s): ./q4 100 1000000 10000

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <valarray>
#include "cw2.hpp"

// Sun's initial conditions, derived by requiring the centre of mass to be at rest:
// M_S * X_S + M_E * X_E = 0  =>  X_S = -(M_E/M_S) * X_E. Same for velocity.
double initial_y_sun() {
    return -(M_EARTH / M_SUN) * Y0_EARTH;
}

double initial_vx_sun() {
    return -(M_EARTH / M_SUN) * VX0_EARTH;
}

// State vector layout:
// {x_star, y_star, vx_star, vy_star, x_planet, y_planet, vx_planet, vy_planet}
valarray<double> rhs_2Body(double /*t*/, const valarray<double>& yvec) {
    double xs = yvec[0],  ys = yvec[1];
    double vxs = yvec[2], vys = yvec[3];
    double xp = yvec[4],  yp = yvec[5];
    double vxp = yvec[6], vyp = yvec[7];

    double dx = xp - xs;
    double dy = yp - ys;
    double r = sqrt(dx * dx + dy * dy);

    valarray<double> dydt(8);
    if (r == 0.0) {
        cerr << "ERROR: zero separation in rhs_2Body.\n";
        return dydt;
    }
    double r3 = r * r * r;

    dydt[0] = vxs;
    dydt[1] = vys;
    dydt[2] = -G_SI * M_EARTH / r3 * (xs - xp);
    dydt[3] = -G_SI * M_EARTH / r3 * (ys - yp);
    dydt[4] = vxp;
    dydt[5] = vyp;
    dydt[6] = -G_SI * M_SUN / r3 * (xp - xs);
    dydt[7] = -G_SI * M_SUN / r3 * (yp - ys);
    return dydt;
}

// rk4.cpp calls rhs(...)
valarray<double> rhs(double t, const valarray<double> yvec) {
    return rhs_2Body(t, yvec);
}

int main(int argc, char* argv[]) {
    if (argc != 3 && argc != 4) {
        cerr << "Usage: " << argv[0] << " <h> <N> [output_dt]\n";
        return 1;
    }

    double h = atof(argv[1]);
    int N = atoi(argv[2]);
    // output_dt defaults to h (write every step) for Q4(b)
    double output_dt = (argc == 4) ? atof(argv[3]) : h;

    if (h <= 0.0 || N <= 0 || output_dt <= 0.0) {
        cerr << "ERROR: h, N and output_dt must be positive.\n";
        return 1;
    }

    int output_every = (int)round(output_dt / h);
    if (output_every < 1 || fabs(output_every * h - output_dt) > 1.0e-9) {
        cerr << "ERROR: output_dt must be an integer multiple of h.\n";
        return 1;
    }

    double Y0_SUN = initial_y_sun();
    double VX0_SUN = initial_vx_sun();

    valarray<double> y = {
        0.0,       Y0_SUN,
        VX0_SUN,   0.0,
        0.0,       Y0_EARTH,
        VX0_EARTH, 0.0
    };

    double t = 0.0;
    ofstream fout("q4_long.dat");
    if (!fout) {
        cerr << "ERROR: could not open q4_long.dat for writing.\n";
        return 1;
    }
    // Use 12-digit precision so small y-displacements over short runs are preserved
    fout.precision(12);

    // columns: t x_star y_star vx_star vy_star x_planet y_planet vx_planet vy_planet
    fout << t << " "
         << y[0] << " " << y[1] << " " << y[2] << " " << y[3] << " "
         << y[4] << " " << y[5] << " " << y[6] << " " << y[7] << "\n";

    for (int i = 1; i <= N; i++) {
        y = RungeKutta4(t, y, h, t + h);
        t += h;
        if (i % output_every == 0) {
            fout << t << " "
                 << y[0] << " " << y[1] << " " << y[2] << " " << y[3] << " "
                 << y[4] << " " << y[5] << " " << y[6] << " " << y[7] << "\n";
        }
    }
    fout.close();
    cout << "Done. Output written to q4_long.dat\n";
    return 0;
}
