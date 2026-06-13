// q3_rand.cpp

// This is a corrected version of the broken code in Appendix B. The original had:
//   - mt19937 gen() declared as a function instead of an object
//   - The for-loop body had no braces, so only the first line was inside the loop
//   - Constants M_1e_AU and dM_1e_AU don't exist (it's M_1e and OR_1e_AU)
//   - It used uniform_real_distribution instead of normal_distribution (Gaussian)
//   - The check tested only the inner HZ boundary, not both inner and outer

#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include "cw2.hpp"

double d_HZ_inner(double starLum, double starTemp, double planetMass) {
    double dT = starTemp - 5780.0;
    double Mp = planetMass / M_EARTH;
    double mass_factor = pow(Mp, 0.1);
    double S = d_inner_coeffs[0];
    double poly = d_inner_coeffs[1] * dT
                + d_inner_coeffs[2] * dT * dT
                + d_inner_coeffs[3] * dT * dT * dT
                + d_inner_coeffs[4] * dT * dT * dT * dT;
    return sqrt(starLum / (S + poly * mass_factor));
}

double d_HZ_outer(double starLum, double starTemp, double planetMass) {
    double dT = starTemp - 5780.0;
    double Mp = planetMass / M_EARTH;
    double mass_factor = pow(Mp, 0.1);
    double S = d_outer_coeffs[0];
    double poly = d_outer_coeffs[1] * dT
                + d_outer_coeffs[2] * dT * dT
                + d_outer_coeffs[3] * dT * dT * dT
                + d_outer_coeffs[4] * dT * dT * dT * dT;
    return sqrt(starLum / (S + poly * mass_factor));
}

bool is_habitable(double starLum, double starTemp,
                  double planetMass, double orbitalRadius) {
    double inner = d_HZ_inner(starLum, starTemp, planetMass);
    double outer = d_HZ_outer(starLum, starTemp, planetMass);
    double r_AU = orbitalRadius / AU_IN_M;
    return (r_AU >= inner && r_AU <= outer);
}

// Function whose root is the temperature at which Earth's orbit (1 AU) equals
// the inner edge of the habitable zone, with L = 1 L_sun, M = M_EARTH.
double f_earth(double T) {
    return d_HZ_inner(1.0, T, M_EARTH) - 1.0;
}

int main() {
    long ns = 1000000;
    mt19937 gen(42);

    // Planet means and 1-sigma errors for mass (kg) and orbital radius (AU)
    string names[7] = {"TRAPPIST-1b", "TRAPPIST-1c", "TRAPPIST-1d", "TRAPPIST-1e",
                       "TRAPPIST-1f", "TRAPPIST-1g", "TRAPPIST-1h"};
    double M_mean[7]  = {M_1b, M_1c, M_1d, M_1e, M_1f, M_1g, M_1h};
    double M_sig[7]   = {dM_1b, dM_1c, dM_1d, dM_1e, dM_1f, dM_1g, dM_1h};
    double OR_mean[7] = {OR_1b_AU, OR_1c_AU, OR_1d_AU, OR_1e_AU,
                         OR_1f_AU, OR_1g_AU, OR_1h_AU};
    double OR_sig[7]  = {dOR_1b_AU, dOR_1c_AU, dOR_1d_AU, dOR_1e_AU,
                         dOR_1f_AU, dOR_1g_AU, dOR_1h_AU};

    double prob[7];

    cout << fixed << setprecision(6);
    cout << "Estimated habitable-zone probabilities using " << ns
         << " Monte Carlo samples\n";
    cout << "Planet          Probability\n";
    cout << "---------------------------\n";

    // Q3(c) and Q3(d): outer loop over planets, inner loop over Monte Carlo samples
    for (int p = 0; p < 7; p++) {
        normal_distribution<double> distL(L_1a, dL_1a);
        normal_distribution<double> distT(T_1a, dT_1a);
        normal_distribution<double> distM(M_mean[p], M_sig[p]);
        normal_distribution<double> distR(OR_mean[p], OR_sig[p]);

        long inside_hz = 0;
        for (long i = 0; i < ns; i++) {
            double starLum = distL(gen);
            double starTemp = distT(gen);
            double planetMass = distM(gen);
            double orbitalRadius = distR(gen) * AU_IN_M;

            if (starLum <= 0.0 || planetMass <= 0.0 || orbitalRadius <= 0.0) {
                continue;
            }
            if (is_habitable(starLum, starTemp, planetMass, orbitalRadius)) {
                inside_hz++;
            }
        }

        prob[p] = (double)inside_hz / (double)ns;
        cout << left << setw(15) << names[p] << right << prob[p] << "\n";
    }

    // Find which planet has its probability closest to 0.5 (most uncertain)
    int most_uncertain = 0;
    double best_score = fabs(prob[0] - 0.5);
    for (int p = 1; p < 7; p++) {
        double score = fabs(prob[p] - 0.5);
        if (score < best_score) {
            best_score = score;
            most_uncertain = p;
        }
    }

    cout << "\nQ3(c): Probability that TRAPPIST-1e is habitable = "
         << prob[3] << "\n";
    cout << "Q3(d): Most uncertain planet = " << names[most_uncertain] << "\n";
    cout << "Q3(d): Likely dominant source of error = orbital radius and "
            "stellar luminosity/temperature near the HZ boundaries.\n";

    // Q3(e): bisection to find T below which Earth becomes uninhabitable
    double a = 4000.0;
    double b = T_SUN;
    double TOL = 1.0e-8;
    int Nmax = 200;

    if (f_earth(a) * f_earth(b) > 0.0) {
        cout << "\nQ3(e): Bisection failed: root not bracketed.\n";
        return 1;
    }

    int n = 0;
    double c = 0.5 * (a + b);
    while (n < Nmax) {
        c = 0.5 * (a + b);
        double fc = f_earth(c);
        if (fabs(fc) < TOL || 0.5 * (b - a) < TOL) {
            n++;
            break;
        }
        if (f_earth(a) * fc < 0.0) {
            b = c;
        } else {
            a = c;
        }
        n++;
    }

    cout << "\nQ3(e): Solar temperature threshold below which Earth becomes "
            "uninhabitable:\n";
    cout << "T_crit = " << setprecision(8) << c << " K\n";
    cout << "Iterations used = " << n << "\n";

    return 0;
}