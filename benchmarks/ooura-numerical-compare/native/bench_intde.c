/* Ooura intde2 standard test integrals — one JSON object per line */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../vendor/intde2.c"

static int nfunc;

static double f1(double x)
{
    nfunc++;
    return 1 / sqrt(x);
}
static double f2(double x)
{
    nfunc++;
    return sqrt(4 - x * x);
}
static double f3(double x)
{
    nfunc++;
    return 1 / (1 + x * x);
}
static double f4(double x)
{
    nfunc++;
    return exp(-x) / sqrt(x);
}
static double f5(double x)
{
    nfunc++;
    return sin(x) / x;
}
static double f6(double x)
{
    nfunc++;
    return cos(x) / sqrt(x);
}

typedef struct {
    const char *id;
    int kind;
    double a, b, omega;
    double (*f)(double);
} Case;

static void emit(const char *id, double value, double reported, int neval)
{
    printf("{\"id\":\"%s\",\"ooura_value\":%.17g,\"ooura_reported_err\":%.17g,\"n_eval\":%d}\n",
           id, value, reported, neval);
}

int main(void)
{
    const int lenaw = 8000;
    const double tiny = 1.0e-307;
    const double eps = 1.0e-15;
    double *aw = calloc((size_t)lenaw, sizeof(double));
    if (!aw) {
        return 1;
    }

    Case cases[] = {
        {"I1", 0, 0.0, 1.0, 0, f1},
        {"I2", 0, 0.0, 2.0, 0, f2},
        {"I3", 1, 0.0, 0, 0, f3},
        {"I4", 1, 0.0, 0, 0, f4},
        {"I5", 2, 0.0, 0, 1.0, f5},
        {"I6", 2, 0.0, 0, 1.0, f6},
    };

    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
        double i = 0, err = 0;
        nfunc = 0;
        if (cases[k].kind == 0) {
            intdeini(lenaw, tiny, eps, aw);
            intde(cases[k].f, cases[k].a, cases[k].b, aw, &i, &err);
        } else if (cases[k].kind == 1) {
            intdeiini(lenaw, tiny, eps, aw);
            intdei(cases[k].f, cases[k].a, aw, &i, &err);
        } else {
            intdeoini(lenaw, tiny, eps, aw);
            intdeo(cases[k].f, cases[k].a, cases[k].omega, aw, &i, &err);
        }
        emit(cases[k].id, i, err, nfunc);
    }
    free(aw);
    return 0;
}