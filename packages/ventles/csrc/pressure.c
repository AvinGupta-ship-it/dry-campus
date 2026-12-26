/* Direct Poisson solver: Fourier transforms in x and y, tridiagonal elimination in z. */
#include "kernel.h"
#include <math.h>
#include <stdlib.h>

int poisson_init(poisson_t *p, const grid_t *g) {
  int nh = g->nx / 2 + 1, dims[2] = {g->ny, g->nx};
  size_t cells = (size_t)g->nx * g->ny;
  p->modes = (size_t)nh * g->ny;
  p->buffer = fftwf_malloc(cells * g->nz * sizeof(float));
  p->hat = fftwf_malloc(p->modes * g->nz * sizeof(fftwf_complex));
  p->cp = fftwf_malloc(p->modes * g->nz * sizeof(float));
  p->den = fftwf_malloc(p->modes * g->nz * sizeof(float));
  if (!p->buffer || !p->hat || !p->cp || !p->den)
    return 1;
  p->forward = fftwf_plan_many_dft_r2c(2, dims, g->nz, p->buffer, NULL, 1, (int)cells, p->hat, NULL, 1,
                                       (int)p->modes, FFTW_MEASURE);
  p->backward = fftwf_plan_many_dft_c2r(2, dims, g->nz, p->hat, NULL, 1, (int)p->modes, p->buffer, NULL, 1,
                                        (int)cells, FFTW_MEASURE);
  double rx2 = 1.0 / ((double)g->dx * g->dx), ry2 = 1.0 / ((double)g->dy * g->dy);
  for (int j = 0; j < g->ny; j++)
    for (int i = 0; i < nh; i++) {
      size_t m = (size_t)j * nh + i;
      double lam = -(2 - 2 * cos(2 * M_PI * i / g->nx)) * rx2 - (2 - 2 * cos(2 * M_PI * j / g->ny)) * ry2;
      double prev = 0;
      for (int k = 0; k < g->nz; k++) {
        double lo = k ? (double)g->rdzc[k] * g->rdzw[k] : 0;
        double up = k < g->nz - 1 ? (double)g->rdzc[k] * g->rdzw[k + 1] : 0;
        double diag = lam - lo - up;
        if (m == 0 && k == 0)
          diag -= (double)g->rdzc[0] * g->rdzc[0]; /* fixes the free constant of the mean mode */
        double den = diag - lo * prev;
        prev = up / den;
        p->den[k * p->modes + m] = (float)(1.0 / den);
        p->cp[k * p->modes + m] = (float)prev;
      }
    }
  return 0;
}

void poisson_free(poisson_t *p) {
  if (p->forward)
    fftwf_destroy_plan(p->forward);
  if (p->backward)
    fftwf_destroy_plan(p->backward);
  fftwf_free(p->buffer);
  fftwf_free(p->hat);
  fftwf_free(p->cp);
  fftwf_free(p->den);
}

/* Replaces the right-hand side in p->buffer by the solution. */
void poisson_solve(poisson_t *p, const grid_t *g) {
  size_t n = 2 * p->modes;
  fftwf_execute(p->forward);
  for (int k = 0; k < g->nz; k++) {
    float *restrict x = (float *)(p->hat + k * p->modes);
    const float *restrict den = p->den + k * p->modes;
    if (k == 0) {
      for (size_t m = 0; m < n; m++)
        x[m] *= den[m >> 1];
    } else {
      const float *restrict y = (const float *)(p->hat + (k - 1) * p->modes);
      float lo = g->rdzc[k] * g->rdzw[k];
#pragma GCC ivdep
      for (size_t m = 0; m < p->modes; m++) {
        x[2 * m] = (x[2 * m] - lo * y[2 * m]) * den[m];
        x[2 * m + 1] = (x[2 * m + 1] - lo * y[2 * m + 1]) * den[m];
      }
    }
  }
  for (int k = g->nz - 2; k >= 0; k--) {
    float *restrict x = (float *)(p->hat + k * p->modes);
    const float *restrict y = (const float *)(p->hat + (k + 1) * p->modes);
    const float *restrict cp = p->cp + k * p->modes;
#pragma GCC ivdep
    for (size_t m = 0; m < p->modes; m++) {
      x[2 * m] -= cp[m] * y[2 * m];
      x[2 * m + 1] -= cp[m] * y[2 * m + 1];
    }
  }
  fftwf_execute(p->backward);
}
