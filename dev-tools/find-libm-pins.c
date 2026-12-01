/* Finds arguments of log, exp and pow for which the C library's result
 * depends on the CPU, for the pins in get_arithmetic_fingerprint()
 * (src/ecoevolity/likelihood.cpp).
 *
 * glibc picks an FMA or a baseline version of log, exp and pow at run time by
 * the CPU's features. GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F
 * hides the features, so the same binary on the same CPU gives both versions.
 *
 *   cc -O1 -o find-libm-pins find-libm-pins.c -lm
 *   ./find-libm-pins dump FUNC > default.FUNC
 *   GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F ./find-libm-pins dump FUNC > nofma.FUNC
 *   ./find-libm-pins pick FUNC K default.FUNC nofma.FUNC [default2.FUNC nofma2.FUNC ...]
 *
 * FUNC is log, exp or pow. `dump` writes the bits of the result for each
 * argument of a fixed scan; `pick` takes the scan's index range in K equal
 * segments and, in each, the hit (a result that differs in every pair of
 * dumps given, e.g. one pair per glibc version) nearest the segment's centre,
 * so the pins are spread over the scanned range. The scans:
 *   log: x = ldexp(1 + m/100000, e), e from -20 to 20, m from 0 to 99999
 *   exp: x = -100 + 200 i / 4000000, i from 0 to 3999999
 *   pow: x = ldexp(1 + m/200000, e), e from -10 to 6, m from 0 to 199999,
 *        y = -3 + 6 frac(0.6180339887498949 (i + 1)) for index i
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const long N_LOG = 41L * 100000, N_EXP = 4000000L, N_POW = 17L * 200000;

static long count(const char * f) {
    return strcmp(f, "log") == 0 ? N_LOG : strcmp(f, "exp") == 0 ? N_EXP : N_POW;
}

static void argument(const char * f, long i, double * x, double * y) {
    *y = 0.0;
    if (strcmp(f, "log") == 0) {
        *x = ldexp(1.0 + (double)(i % 100000) / 100000.0, (int)(i / 100000) - 20);
    }
    else if (strcmp(f, "exp") == 0) {
        *x = -100.0 + 200.0 * (double)i / 4000000.0;
    }
    else {
        double t = 0.6180339887498949 * (double)(i + 1);
        *x = ldexp(1.0 + (double)(i % 200000) / 200000.0, (int)(i / 200000) - 10);
        *y = -3.0 + 6.0 * (t - floor(t));
    }
}

int main(int argc, char ** argv) {
    if (argc >= 3 && strcmp(argv[1], "dump") == 0) {
        long n = count(argv[2]);
        for (long i = 0; i < n; ++i) {
            volatile double x, y;
            double a, b;
            argument(argv[2], i, &a, &b);
            x = a;
            y = b;
            double r = strcmp(argv[2], "log") == 0 ? log(x)
                    : strcmp(argv[2], "exp") == 0 ? exp(x) : pow(x, y);
            fwrite(&r, sizeof r, 1, stdout);
        }
        return 0;
    }
    if (argc >= 6 && strcmp(argv[1], "pick") == 0 && (argc % 2) == 0) {
        const char * f = argv[2];
        long k = atol(argv[3]), n = count(f);
        int pairs = (argc - 4) / 2;
        double ** data = malloc(sizeof(double *) * (size_t)(2 * pairs));
        for (int j = 0; j < 2 * pairs; ++j) {
            data[j] = malloc(sizeof(double) * (size_t)n);
            FILE * in = fopen(argv[4 + j], "rb");
            if (!in || fread(data[j], sizeof(double), (size_t)n, in) != (size_t)n) {
                fprintf(stderr, "cannot read %s\n", argv[4 + j]);
                return 1;
            }
            fclose(in);
        }
        long hits = 0;
        char * hit = calloc((size_t)n, 1);
        for (long i = 0; i < n; ++i) {
            int all = 1;
            for (int p = 0; p < pairs; ++p) {
                if (memcmp(&data[2 * p][i], &data[2 * p + 1][i], 8) == 0) all = 0;
            }
            hit[i] = (char)all;
            hits += all;
        }
        printf("// %s: %ld hits in %ld points\n", f, hits, n);
        for (long s = 0; s < k; ++s) {
            long lo = s * n / k, hi = (s + 1) * n / k, mid = (lo + hi) / 2, best = -1;
            for (long d = 0; d < (hi - lo) / 2 + 1 && best < 0; ++d) {
                if (mid - d >= lo && hit[mid - d]) best = mid - d;
                else if (mid + d < hi && hit[mid + d]) best = mid + d;
            }
            if (best < 0) {
                printf("// segment %ld: no hit\n", s);
                continue;
            }
            double x, y;
            argument(f, best, &x, &y);
            if (strcmp(f, "pow") == 0) printf("    {%.17g, %.17g},  // index %ld\n", x, y, best);
            else printf("    %.17g,  // index %ld\n", x, best);
        }
        return 0;
    }
    fprintf(stderr, "usage: see the comment at the top of this file\n");
    return 2;
}
