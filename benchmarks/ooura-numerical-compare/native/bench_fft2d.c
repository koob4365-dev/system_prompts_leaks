/* 2D FFT round-trip (Ooura fftsg2d), JSON output */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "alloc.h"

#define MAX(x, y) ((x) > (y) ? (x) : (y))
#define RND(p) ((*(p) = (*(p) * 7141 + 54773) % 259200) * (1.0 / 259200.0))

static void putdata2d(int n1, int n2, double **a)
{
    int i, j, seed = 0;
    for (i = 0; i < n1; i++) {
        for (j = 0; j < n2; j++) {
            a[i][j] = RND(&seed);
        }
    }
}

static double errorcheck2d(int n1, int n2, double scale, double **a)
{
    int i, j, seed = 0;
    double err = 0, e;
    for (i = 0; i < n1; i++) {
        for (j = 0; j < n2; j++) {
            e = RND(&seed) - a[i][j] * scale;
            err = MAX(err, fabs(e));
        }
    }
    return err;
}

void cdft2d(int, int, int, double **, double *, int *, double *);
void rdft2d(int, int, int, double **, double *, int *, double *);

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "usage: %s <n1> <n2> (powers of 2)\n", argv[0]);
        return 2;
    }
    int n1 = atoi(argv[1]);
    int n2 = atoi(argv[2]);
    if (n1 < 2 || n2 < 2 || (n1 & (n1 - 1)) || (n2 & (n2 - 1))) {
        fprintf(stderr, "n1,n2 must be powers of 2\n");
        return 2;
    }
    double **a = alloc_2d_double(n1, n2);
    int n = MAX(n1, n2 / 2);
    int *ip = alloc_1d_int(2 + (int)sqrt(n + 0.5));
    n = MAX(n1, n2) * 3 / 2;
    double *w = alloc_1d_double(n);
    ip[0] = 0;

    putdata2d(n1, n2, a);
    cdft2d(n1, n2, 1, a, NULL, ip, w);
    cdft2d(n1, n2, -1, a, NULL, ip, w);
    double err_cdft = errorcheck2d(n1, n2, 2.0 / n1 / n2, a);

    ip[0] = 0;
    putdata2d(n1, n2, a);
    rdft2d(n1, n2, 1, a, NULL, ip, w);
    rdft2d(n1, n2, -1, a, NULL, ip, w);
    double err_rdft = errorcheck2d(n1, n2, 2.0 / n1 / n2, a);

    printf("{\"n1\":%d,\"n2\":%d,\"ooura_cdft2d_roundtrip_max_err\":%.17e,"
           "\"ooura_rdft2d_roundtrip_max_err\":%.17e}\n",
           n1, n2, err_cdft, err_rdft);

    free_1d_double(w);
    free_1d_int(ip);
    free_2d_double(a);
    return 0;
}