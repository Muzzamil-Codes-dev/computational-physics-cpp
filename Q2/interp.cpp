#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <cmath>

/* Given an array of coordinates xi for an
 * ordered uniform grid of size n and a
 * value x, locate the index i for which
 * x \in [xi[i], xi[i+1]). (We assume that
 * the grid is given in incremental order
 * i.e. xi[i+1] - xi[i] > 0) */
int locate(int n, double *xi, double x) {

    int idx;
    double a, b, dx;

    /* assign edge values of interpolation interval */
    a = xi[0];
    b = xi[n-1];

    /* Calculate step size */
    dx = (b-a)/(n-1);

    /* Check that x \in [a,b] */
    if (x < a || x > b) {
      std::cerr << "ERROR: Cannot locate index. Coordinate x=" << x << " lies outside the interpolation interval [" << xi[0] << ", " << xi[n-1] << "]." << std::endl;
        return -1;
    }

    /* Special treatment if x=b */
    if (x==b) return n-1;

    /* Find index assuming uniform grid */
    idx = floor((x-a)/dx);

    return idx;
}

/* Given an array xi of n grid points, calculate
 * the k-th Lagrange polynomial of degree n-1 that
 * has roots at each grid point except for xi[k]
 * and that is normalised so that its value on
 * xi[k] is 1.0. */
double Lagrange_Nk(int n, int k, double *xi, double x) {

    double prod = 1.0;

    /* For loop that calculates the product
     * of Eq.(7) from the Lecture Notes */
    for (int i=0;i<n;i++) {
        if (i==k) continue;
        prod *= (x - xi[i])/(xi[k] - xi[i]);
    }

    return prod;
}

/* Given an array xi of n grid points, and an array
 * yi of n values, calculate the Lagrange interpolant
 * that passes from all data points (xi[i],yi[i]) and
 * return its value at a given point x in [xi[0],xi[n-1]]. */
double Lagrange_N(int n, double *xi, double *yi, double x) {

    int k;
    double sum = 0.0;

    /* Perform the linear superposition of all L_Nk(x) */
    for (k=0;k<n;k++) {
        sum += yi[k] * Lagrange_Nk(n, k, xi, x);
    }

    return sum;
}

/* Alternative way of performing interpolation */

/* Compute the coefficients of the interpolating polynomial
 * for the data (x_i, y_i), using Newton's formula with
 * divided differences. */
int interp_coeffs(double *coeffs,    // output interpolating polynomial coefficients
                  const double *xi,  // input abscissas
                  const double *yi,  // input ordinates
                  int n     // input data size
                  ) {
    double divided_differences[n][n];

    // Initialize the first column with yi values
    for (int i = 0; i < n; i++) {
        divided_differences[i][0] = yi[i];
    }

    // Compute divided differences table
    for (int j = 1; j < n; j++) {
        for (int i = 0; i < n - j; i++) {
          if (xi[i+j] - xi[i] == 0) {
            std::cerr << "ERROR: identical grid points found.\nExiting..." << std::endl;
            return -1;
          }
            divided_differences[i][j] =
                (divided_differences[i + 1][j - 1] - divided_differences[i][j - 1]) / (xi[i + j] - xi[i]);
        }
    }

    /* Extract coefficients from divided differences */
    for (int i = 0; i < n; i++) {
        coeffs[i] = divided_differences[0][i];
    }

    return 0;
}

/* Function that evaluates the interpolating polynomial at a given x
 * given its coefficients that interp_coeffs() computed for the grid xi */
double poly_eval(const double *coeffs, const double *xi, int n, double x) {
    /* Evaluate interpolating polynomial using nested form.
     * Start with higher order coefficient (see e.g. Numerical
     * Recipes 3rd Ed. Sec.3.2) */
    float result = coeffs[n - 1];

    for (int i = n - 2; i >= 0; i--) {
        result = result * (x - xi[i]) + coeffs[i];
    }

    return result;
}