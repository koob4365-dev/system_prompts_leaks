/* Double-precision Ooura-modified AGM pi vs classical Brent–Salamin — JSON */
#define _USE_MATH_DEFINES
#include <float.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif
#include <stdio.h>
#include <stdlib.h>

#define SQRT_SQRT_EPSILON (3.725290298461914e-09)

static double pi_ooura_modified_agm(void)
{
    double c = sqrt(0.125);
    double a = 1 + 3 * c;
    double b = sqrt(a);
    double e = b - 0.625;
    b = 2 * b;
    c = e - c;
    a = a + e;
    int npow = 4;
    do {
        npow *= 2;
        e = (a + b) / 2;
        b = sqrt(a * b);
        e = e - b;
        b = 2 * b;
        c = c - e;
        a = e + b;
    } while (e > SQRT_SQRT_EPSILON);
    e = e * e / 4;
    a = a + b;
    return (a * a - e - e / 2) / (a * c - e) / npow;
}

static double pi_classical_agm(void)
{
    double a = 1.0;
    double b = 1.0 / sqrt(2.0);
    double t = 0.25;
    double p = 1.0;
    while (fabs(a - b) > DBL_EPSILON) {
        double a_next = (a + b) / 2;
        double b_next = sqrt(a * b);
        t -= p * (a - a_next) * (a - a_next);
        p *= 2;
        a = a_next;
        b = b_next;
    }
    return (a + b) * (a + b) / (4 * t);
}

int main(void)
{
    double pi_ref = M_PI;
    double o = pi_ooura_modified_agm();
    double c = pi_classical_agm();
    printf("{\"ooura_modified_agm_pi\":%.17g,\"classical_agm_pi\":%.17g,"
           "\"abs_err_ooura\":%.17e,\"abs_err_classical\":%.17e}\n",
           o, c, fabs(o - pi_ref), fabs(c - pi_ref));
    return 0;
}