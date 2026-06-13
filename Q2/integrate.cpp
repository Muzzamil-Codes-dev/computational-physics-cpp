#include <cstdint>
#include <ios>
#include <iostream>
#include <iomanip>
#include <iterator>
#include <valarray>
#include <cmath>

using namespace std;

/* Ex. 8.1 */

/* Integrant function */
double f(double x) {
    return exp(x);
}

/* Exact integral of f from 0 to x */
double intf_0_x(double x) {
    return exp(x) - 1.0;
}

/* Calculates relative error between approximated
 * value fbx and true value fx */
double Rf(double fbx, double fx) {
    return fabs(fbx/fx - 1.0);
}

/* Simple trapezium rule */
double trapz(double *xi, double *fi) {
    double sum = fi[0] + fi[1];
    double h = xi[1] - xi[0];

    return 0.5 * sum * h;
}


/* Ex. 8.1.2 */
/* Simple Simpson rule */
double simpson(double *xi, double *fi) {
    double sum = fi[0] + 4*fi[1] + fi[2];
    double h = xi[1] - xi[0];

    return sum * h / 3.0;
}

// Could have also done:
// double trapz(double xi[2], double fi[2]) {...}
// double simpson(double xi[3], double fi[3]) {...}


/* Ex. 8.2 */
/* Composite trapezium rule */
double trapz(double *xi, double *fi, int n) {
    double sum = 0.0;
    for (int i = 0; i < n-1; i++) {
        sum += trapz((xi+i), (fi+i));
    }
    return sum;
}

/* Composite Simpson rule */
double simpson(double *xi, double *yi, int n) {
    if (!(n%2)) {
        cerr << "ERROR: Odd number of segments given for composite Simpson integration!" << endl;
        exit(-1);
    }
    double sum = 0.0;
    for (int i = 0; i < (n-1)/2; i++) {
        sum += simpson((xi+2*i), (yi+2*i));
    }
    return sum;
}

/* Ex. 8.5 */

/* Create valarray of N double-type integers ranging from 0 to N-1 */
valarray<double> arange(size_t n) {
    valarray<double> res(n);

    for (int i=0; i<n; i++) res[i] = i;
    return res;
}

/* Overload arange to work for arbitrary interval and cover it
 * with a uniform grid of n points */
valarray<double> arange(double a, double b, size_t n) {
    return a + (b-a)/n*arange(n);
}

/* print line with components of valarray */
void print_valarray(valarray<double> v) {
    cout << "[ " ;
    for(int i=0; i < v.size(); i++) {
        cout << v[i] << ' ';
    }
    cout << "]" << endl;
}

/* Calculates array of trapezoid coefficients c_i,
 * given N segments of equal step-size h. Single-step
 * corresponds to N=1, h = b-a */
valarray<double> trapz_coeffs(int N, double h) {
  valarray<double> ci(1.0, N+1);
  ci[0] = 0.5;
  ci[N] = 0.5;

  return h*ci;
}


/* Calculates vector of simpson coefficients c_i,
 * given N segments of equal step-size h. Single-step
 * corresponds to N=2, h = (b-a)/2 */
valarray<double> simpson_coeffs(int N, double h) {
    if (N%2) {
        cout << "ERROR: Need even number of segments for composite Simpson integration!" << endl;
        exit(-1);
    }
    valarray<double> ci(2.0/3.0, N+1);
    for (int i = 0; i < ci.size(); i++) {
        ci[i] += (2.0/3.0 * (i % 2));
    }
    ci[0] = ci[N] = 1.0/3.0;
    return h*ci;
}

/* We define a function that takes care of numerical integration in 1D,
 * given the integration limits a, b, the function-pointer to the
 * real-valued integrant f(x), the number of segments N to split the
 * domain into (defaults to 10) and the Newton-Cotes formula to use,
 * based on its number of points, e.g. 2: trapezoid, 3: Simpson, etc. */

double nintegrate1D(double a, double b,         // limits of integration
                    double (*func) (double x),  // integrand function pointer
                    size_t N=10,                // number of segments to split domain
                    int NCpoints=2              // use n-point Newton-Cotes formula
                    ) {
    /* set up grid and evaluate f(x) on the grid points x_i to obtain f_i */
    double h = (b-a)/N;
    valarray<double> xi = arange(N+1)*h + a;
    valarray<double> fi = xi.apply(func);

    /* compute array of coefficients c_i based on the chosen rule */
    valarray<double> ci(N+1);

    switch (NCpoints) {
        case 2:  // trapezoid rule
            ci = trapz_coeffs(N, h);
            break;
        case 3:  // Simpson's rule
            ci = simpson_coeffs(N, h);
            break;
            // ... add more here
        default:
            cout << "Newton-Cotes " << NCpoints << "-point formula not available. Exiting..." << endl;
            return -1;
            }

    /* perform discrete sum \sum_{i=0}^{N} c_i f_i */
    return (ci*fi).sum();
}


int main(int argc, char *argv[]) {

    cout << "SIZE_MAX = " << SIZE_MAX << endl;
    cout << endl << "============\nExercise 8.1\n============\n" << endl;
    /* Ex. 8.1.3 */
    double a, b;
    double h = 1.0;
    a = 0.0;
    b = h;

    double xt[2] = {a, b};
    double ft[2] = {f(xt[0]), f(xt[1])};

    double xs[3] = {a, 0.5*(a + b), b};
    double fs[3] = {f(xs[0]), f(xs[1]), f(xs[2])};

    double res, res_trap, res_simp;

    res = intf_0_x(h);
    res_trap = trapz(xt, ft);
    res_simp = simpson(xs, fs);

    cout << "Exact value of integral: " << scientific << res << endl;
    cout << "Trapezoid rule:\t" << scientific << res_trap << '\t';
    cout << "Error: " << scientific << Rf(res_trap, res) << endl;
    cout << "Simpson rule:  \t" << scientific << res_simp << '\t';
    cout << "Error: " << scientific << Rf(res_simp, res) << endl;

    /* Ex. 8.1.4 */
    cout << endl << "============\nExercise 8.1.4\n============\n" << endl;
    while (h > 1E-4) {
        h /= 2.0;

        double xti[2] = {0.0, h};
        double fti[2] = {f(xti[0]), f(xti[1])};

        double xsi[3] = {0.0, h/2.0, h};
        double fsi[3] = {f(xsi[0]), f(xsi[1]), f(xsi[2])};

        res = intf_0_x(h);
        res_trap = trapz(xti, fti);
        res_simp = simpson(xsi, fsi);
        cout << fixed << setw(9) << h << ' ' << scientific << setprecision(7) << res << ' ';
        cout << res_trap << ' ' << Rf(res_trap, res) << ' ' << res_simp << ' ' << Rf(res_simp, res) << endl;
    }


    /* Ex. 8.2 */

    cout << endl << "============\nExercise 8.2\n============\n" << endl;

    // Define grid
    int n = 11;
    cout << "Enter n: " ;
    cin >> n;
    double dx = (b-a)/(n-1);
    double xi[n], fi[n];

    /* Populate data on grid */
    for (int i=0; i<n; i++) {
        xi[i] = a + i*dx;
        fi[i] = f(xi[i]);
    }

    /* Compute integral analytically and numerically */
    res = intf_0_x(b);
    double res_ctrap = trapz(xi, fi, n);
    double res_csimp = simpson(xi, fi, n);
    cout << "Composite trapezoid rule (n=" << n << "): " << res_ctrap << '\t' << Rf(res_ctrap, res) << endl;
    cout << "Composite Simpson rule (n=" << n << "):   " << res_csimp << '\t' << Rf(res_csimp, res) << endl;

    /* Ex. 8.5 */

    cout << endl << "============\nExercise 8.5\n============\n" << endl;

    cout << "Using the new nintegrate1D() function with trapezoid: " << nintegrate1D(a, b, &f, n-1) << endl;
    cout << "Using the new nintegrate1D() function with Simpson's: " << nintegrate1D(a, b, &f, n-1, 3) << endl;

    return 0;
}