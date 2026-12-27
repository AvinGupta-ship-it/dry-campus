/* Scalar transport: third-order upwind-biased advection with the Koren limiter, gradient diffusion. */
#include "kernel.h"
#include <math.h>
#include <string.h>

static inline ptrdiff_t in_plane(const grid_t *g, int i, int j) {
  return (ptrdiff_t)(j + GHOST) * g->sx + i + GHOST;
}

/* Limited face value from upstream values a (far) and b (near) and downstream value c. */
static inline real limited(real a, real b, real c, real third) {
  real d = c - b, e = b - a;
  real s = e > 0 ? 1.f : -1.f;
  real r = d * s, ae = e * s;
  real x = fminf(2 * r, fminf(third * ae + (1 - third) * r, 2 * ae));
  x = x > 0 ? x : 0;
  return b + .5f * s * x;
}

static void vertical_flux(const grid_t *g, const vl_config *c, const mask_t *mask, int k, int background,
                          const real *w, const real *s, const real *nu, real *restrict fz) {
  const ptrdiff_t sxy = g->sxy;
  if (k == 0 || k == g->nz) {
    real f = (k == 0 && background) ? (real)c->surface_flux : 0;
    for (ptrdiff_t m = 0; m < sxy; m++)
      fz[m] = f;
    return;
  }
  const real rpr = (real)(.5 / c->prandtl_t) * g->rdzw[k];
  const real third = c->limiter ? 0 : 1.f / 3.f;
  const ptrdiff_t lo2 = k > 1 ? 2 * sxy : sxy;
  for (int j = 0; j < g->ny; j++) {
    ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
#pragma GCC ivdep
    for (int i = 0; i < g->nx; i++) {
      ptrdiff_t m = o + i;
      real up = limited(s[m - lo2], s[m - sxy], s[m], third), dn = limited(s[m + sxy], s[m], s[m - sxy], third);
      real adv = w[m] > 0 ? w[m] * up : w[m] * dn;
      real dif = rpr * (nu[m] + nu[m - sxy]) * (s[m] - s[m - sxy]);
      fz[q + i] = adv - dif;
    }
    if (k < mask->top) {
      const real *mz = mask->mz + (ptrdiff_t)k * sxy + q, *md = mask->mzd + (ptrdiff_t)k * sxy + q;
#pragma GCC ivdep
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t m = o + i;
        real dif = rpr * (nu[m] + nu[m - sxy]) * (s[m] - s[m - sxy]);
        fz[q + i] = mz[i] * (fz[q + i] + (1 - md[i]) * dif);
      }
    }
  }
}

void advance_scalar(const grid_t *g, const vl_config *c, workspace_t *ws, const mask_t *mask, real h, int background,
                    const real *u, const real *v, const real *w, const real *s, const real *nu, const real *s0,
                    real *sn) {
  const ptrdiff_t sx = g->sx, sxy = g->sxy;
  const real ix = g->rdx, iy = g->rdy, rpr = (real)(.5 / c->prandtl_t), third = c->limiter ? 0 : 1.f / 3.f;
  real *fx = ws->plane[12], *fy = ws->plane[13], *fl = ws->plane[14], *fu = ws->plane[15];
  vertical_flux(g, c, mask, 0, background, w, s, nu, fl);
  for (int k = 0; k < g->nz; k++) {
    const real rz = g->rdzc[k];
    vertical_flux(g, c, mask, k + 1, background, w, s, nu, fu);
    for (int j = 0; j <= g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
#pragma GCC ivdep
      for (int i = 0; i <= g->nx; i++) {
        ptrdiff_t m = o + i;
        real xp = limited(s[m - 2], s[m - 1], s[m], third), xm = limited(s[m + 1], s[m], s[m - 1], third);
        real yp = limited(s[m - 2 * sx], s[m - sx], s[m], third), ym = limited(s[m + sx], s[m], s[m - sx], third);
        fx[q + i] = (u[m] > 0 ? u[m] * xp : u[m] * xm) - rpr * ix * (nu[m] + nu[m - 1]) * (s[m] - s[m - 1]);
        fy[q + i] = (v[m] > 0 ? v[m] * yp : v[m] * ym) - rpr * iy * (nu[m] + nu[m - sx]) * (s[m] - s[m - sx]);
      }
      if (k < mask->top) {
        const real *mx = mask->mx + (ptrdiff_t)k * sxy + q, *my = mask->my + (ptrdiff_t)k * sxy + q;
#pragma GCC ivdep
        for (int i = 0; i <= g->nx; i++) {
          fx[q + i] *= mx[i];
          fy[q + i] *= my[i];
        }
      }
    }
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
#pragma GCC ivdep
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t m = o + i, n = q + i;
        sn[m] = s0[m] + h * ((fx[n] - fx[n + 1]) * ix + (fy[n] - fy[n + sx]) * iy + (fl[n] - fu[n]) * rz);
      }
      if (background && c->strat) {
        real gl = .5f * (real)c->strat[k], gu = .5f * (real)c->strat[k + 1];
#pragma GCC ivdep
        for (int i = 0; i < g->nx; i++) {
          ptrdiff_t m = o + i;
          sn[m] -= h * (gl * w[m] + gu * w[m + sxy]);
        }
      }
    }
    real *t = fl;
    fl = fu, fu = t;
  }
}
