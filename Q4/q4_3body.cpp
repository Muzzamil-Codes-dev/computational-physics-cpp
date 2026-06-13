// q4_3body.cpp
// Q4(d): three-body simulation of Sun, Earth, Jupiter using RK4.

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <list>
#include <valarray>
#include "cw2.hpp"
#include "Planet.hpp"
#include "System.hpp"

// Masses of the three bodies in the same order as the state vector y.
// Defined at file scope so rhs_3Body can access them; rk4.cpp's RK4 calls rhs(...)
// without taking extra parameters, so this is the simplest way to share the masses.
static double mass_sun, mass_earth, mass_jup;

valarray<double> rhs_3Body(double /*t*/, const valarray<double>& yvec) {
    // State vector layout (12 entries):
    //   sun:    y[0]  y[1]  y[2]  y[3]   (x, y, vx, vy)
    //   earth:  y[4]  y[5]  y[6]  y[7]
    //   jup:    y[8]  y[9]  y[10] y[11]
    valarray<double> dydt(12);

    double xs = yvec[0],  ys = yvec[1];
    double xe = yvec[4],  ye = yvec[5];
    double xj = yvec[8],  yj = yvec[9];

    // Distances between each pair of bodies
    double dx_se = xs - xe, dy_se = ys - ye;
    double dx_sj = xs - xj, dy_sj = ys - yj;
    double dx_ej = xe - xj, dy_ej = ye - yj;

    double r_se = sqrt(dx_se*dx_se + dy_se*dy_se);
    double r_sj = sqrt(dx_sj*dx_sj + dy_sj*dy_sj);
    double r_ej = sqrt(dx_ej*dx_ej + dy_ej*dy_ej);

    double r_se3 = r_se * r_se * r_se;
    double r_sj3 = r_sj * r_sj * r_sj;
    double r_ej3 = r_ej * r_ej * r_ej;

    // Sun: position derivative = velocity, velocity derivative = -G*M_e/r^3 * r_se - G*M_j/r^3 * r_sj
    dydt[0] = yvec[2];
    dydt[1] = yvec[3];
    dydt[2] = -G_SI * mass_earth / r_se3 * dx_se - G_SI * mass_jup / r_sj3 * dx_sj;
    dydt[3] = -G_SI * mass_earth / r_se3 * dy_se - G_SI * mass_jup / r_sj3 * dy_sj;

    // Earth
    dydt[4] = yvec[6];
    dydt[5] = yvec[7];
    dydt[6] =  G_SI * mass_sun / r_se3 * dx_se - G_SI * mass_jup / r_ej3 * dx_ej;
    dydt[7] =  G_SI * mass_sun / r_se3 * dy_se - G_SI * mass_jup / r_ej3 * dy_ej;

    // Jupiter
    dydt[8]  = yvec[10];
    dydt[9]  = yvec[11];
    dydt[10] =  G_SI * mass_sun   / r_sj3 * dx_sj + G_SI * mass_earth / r_ej3 * dx_ej;
    dydt[11] =  G_SI * mass_sun   / r_sj3 * dy_sj + G_SI * mass_earth / r_ej3 * dy_ej;

    return dydt;
}

// rk4.cpp calls rhs(...) which we route to rhs_3Body for this question
valarray<double> rhs(double t, const valarray<double> yvec) {
    return rhs_3Body(t, yvec);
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

    // Initial positions and velocities of Sun, Earth, Jupiter
    valarray<double> sun_X = {0.0, 0.0};
    valarray<double> sun_V = {0.0, 0.0};
    valarray<double> earth_X = {0.0, Y0_EARTH};
    valarray<double> earth_V = {VX0_EARTH, 0.0};
    valarray<double> jup_X = {X0_JUP, Y0_JUP};
    valarray<double> jup_V = {VX0_JUP, VY0_JUP};

    // Build a System object so we can use get_barycenter_velocity() to remove COM drift
    list<Planet> planets;
    planets.push_back(Planet("Earth", M_EARTH, R_EARTH, earth_X, earth_V));
    planets.push_back(Planet("Jupiter", M_JUPITER, 0.0, jup_X, jup_V));
    System solar("Solar System", "Sun", M_SUN, R_SUN, T_SUN, 1.0,
                 sun_X, sun_V, planets);

    valarray<double> vcom = solar.get_barycenter_velocity();
    valarray<double> sun_V_corr   = sun_V   - vcom;
    valarray<double> earth_V_corr = earth_V - vcom;
    valarray<double> jup_V_corr   = jup_V   - vcom;

    mass_sun   = M_SUN;
    mass_earth = M_EARTH;
    mass_jup   = M_JUPITER;

    valarray<double> y(12);
    y[0]  = sun_X[0];     y[1]  = sun_X[1];
    y[2]  = sun_V_corr[0]; y[3] = sun_V_corr[1];
    y[4]  = earth_X[0];   y[5]  = earth_X[1];
    y[6]  = earth_V_corr[0]; y[7] = earth_V_corr[1];
    y[8]  = jup_X[0];     y[9]  = jup_X[1];
    y[10] = jup_V_corr[0]; y[11] = jup_V_corr[1];

    double t = 0.0;
    ofstream fout("q4_3body.dat");
    if (!fout) {
        cerr << "ERROR: could not open q4_3body.dat for writing.\n";
        return 1;
    }

    // columns: t  xs ys  xe ye  xj yj
    fout << t << " "
         << y[0] << " " << y[1] << " "
         << y[4] << " " << y[5] << " "
         << y[8] << " " << y[9] << "\n";

    for (int i = 0; i < N; i++) {
        y = RungeKutta4(t, y, h, t + h);
        t += h;
        fout << t << " "
             << y[0] << " " << y[1] << " "
             << y[4] << " " << y[5] << " "
             << y[8] << " " << y[9] << "\n";
    }
    fout.close();
    cout << "Done. Output written to q4_3body.dat\n";
    return 0;
}