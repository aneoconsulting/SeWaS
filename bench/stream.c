/* Minimal STREAM-like bandwidth test (copy, scale, add, triad), fp64, OpenMP.
 * Arrays of N doubles each, far larger than the 2 MB L3. Best of NTIMES. */
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef N
#define N (32 * 1024 * 1024) /* 256 MiB per array */
#endif
#define NTIMES 10

static double a[N], b[N], c[N];

int main(void)
{
  const double s = 3.0;
#pragma omp parallel for
  for (long i = 0; i < N; i++) { a[i] = 1.0; b[i] = 2.0; c[i] = 0.0; }

  double best[4] = { 1e30, 1e30, 1e30, 1e30 };
  const double bytes[4] = { 2.0 * 8 * N, 2.0 * 8 * N, 3.0 * 8 * N, 3.0 * 8 * N };
  const char* name[4] = { "Copy", "Scale", "Add", "Triad" };

  for (int k = 0; k < NTIMES; k++) {
    double t;
    t = omp_get_wtime();
#pragma omp parallel for
    for (long i = 0; i < N; i++) c[i] = a[i];
    t = omp_get_wtime() - t; if (t < best[0]) best[0] = t;
    t = omp_get_wtime();
#pragma omp parallel for
    for (long i = 0; i < N; i++) b[i] = s * c[i];
    t = omp_get_wtime() - t; if (t < best[1]) best[1] = t;
    t = omp_get_wtime();
#pragma omp parallel for
    for (long i = 0; i < N; i++) c[i] = a[i] + b[i];
    t = omp_get_wtime() - t; if (t < best[2]) best[2] = t;
    t = omp_get_wtime();
#pragma omp parallel for
    for (long i = 0; i < N; i++) a[i] = b[i] + s * c[i];
    t = omp_get_wtime() - t; if (t < best[3]) best[3] = t;
  }
  printf("threads=%d", omp_get_max_threads());
  for (int j = 0; j < 4; j++) printf(" %s=%.2f", name[j], bytes[j] / best[j] / 1e9);
  printf(" GB/s (check a[1]=%g)\n", a[1]);
  return 0;
}
