#ifndef ROOT_FINDER_HPP_
#define ROOT_FINDER_HPP_


double f_lecture_notes(double x);
double fp_lecture_notes(double x);
double test_f1(double x);
double test_f1p(double x);
double test_f2(double x);
double test_f2p(double x);
double f(double x);
double fp(double x);

int bisection(double &xi, double a0, double b0, double TOL);
int newton_raphson(double &xi, double x0, int Nmax, double TOL);
int secant(double &xi, double x0, double x1, int Nmax, double TOL);

#endif // ROOT_FINDER_HPP_