#include <iostream>
#include <cmath>
#include "root_finder.hpp"

int secant(double &xi, double x0, double x1, int Nmax, double TOL) {

    /* Initialize Algorithm */

    double x, xp, f_x, f_xp, fp_x, dx;
    int i;

    x = x0;
    xp = x1;
    f_x = f(x0);
    f_xp = f(xp);
    fp_x = (f_xp - f_x)/(xp - x);
    dx = -f_x/fp_x;

    /* Run Iteration Loop */

    i=0;

    while ((fabs(dx) > TOL) && (i<Nmax)) {
        dx = -f_x/fp_x;
        xp = x;
        x += dx;

        f_xp = f_x;
        f_x = f(x);

        fp_x = (f_x - f_xp)/(x - xp);

        i++;
    }

    xi = x;

    if (i>=Nmax) return -1;
    else std::cout << "Secant finished after " << i << " iterations." << std::endl;

    return 0;
}