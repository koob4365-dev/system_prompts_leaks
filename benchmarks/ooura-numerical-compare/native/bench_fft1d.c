/* 1D FFT round-trip max error (Ooura fftsg), JSON line output */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX(x, y) ((x) > (y) ? (x) : (y))

#define RND(p) ((*(p) = (*(p) * 7141 + 54773) % 259200) * (1.0 / 259200.0))

static void putdata(int nini, int nend, double *a)
{
    int j, seed = 0;
    for (j = nini; j <= nend; j++) {
        a[j] = RND(&seed);
    }
}

static double errorcheck(int nini, int nend, double scale, double *a)
{
    int j, seed = 0;
    double err = 0, e;
    for (j = nini; j <= nend; j++) {
        e = RND(&seed) - a[j] * scale;
        err = MAX(err, fabs(e));
    }
    return err;
}

void cdft(int, int, double *, int *, double *);
void rdft(int, int, double *, int *, double *);

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s <n_power_of_2>\n", argv[0]);
        return 2;
    }
    int n = atoi(argv[1]);
    if (n < 2 || (n & (n - 1)) != 0) {
        fprintf(stderr, "n must be power of 2 >= 2\n");
        return 2;
    }
    int ip_cap = 2 + (int)sqrt(n + 0.5);
    int *ip = calloc((size_t)ip_cap, sizeof(int));
    double *w = calloc((size_t)(n * 5 / 4 + 1), sizeof(double));
    double *a = calloc((size_t)(n + 1), sizeof(double));
    if (!ip || !w || !a) {
        return 1;
    }
    ip[0] = 0;
    putdata(0, n - 1, a);
    cdft(n, 1, a, ip, w);
    cdft(n, -1, a, ip, w);
    double err_cdft = errorcheck(0, n - 1, 2.0 / n, a);

    ip[0] = 0;
    putdata(0, n - 1, a);
    rdft(n, 1, a, ip, w);
    rdft(n, -1, a, ip, w);
    double err_rdft = errorcheck(0, n - 1, 2.0 / n, a);

    printf("{\"n\":%d,\"ooura_cdft_roundtrip_max_err\":%.17e,\"ooura_rdft_roundtrip_max_err\":%.17e}\n",
           n, err_cdft, err_rdft);
    free(a);
    free(w);
    free(ip);
    return 0;
}