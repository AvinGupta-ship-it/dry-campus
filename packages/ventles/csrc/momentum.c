/* Momentum tendencies in conservative form with second-order central fluxes.
 * The symmetric flux tensor T_ij = u_i u_j - 2 nu S_ij is evaluated once per face or edge, plane by plane. */
#include "kernel.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

int workspace_init(workspace_t *ws, const grid_t *g) {
  for (int i = 0; i < 24; i++) {
    ws->plane[i] = aligned_alloc(64, ((size_t)g->sxy * sizeof(real) + 63) / 64 * 64);
    if (!ws->plane[i])
      return 1;
    memset(ws->plane[i], 0, (size_t)g->sxy * sizeof(real));
  }
  return 0;
}

void workspace_free(workspace_t *ws) {
  for (int i = 0; i < 24; i++)
    free(ws->plane[i]);
}

/* Offset of (i, j) inside one plane. */
static inline ptrdiff_t in_plane(const grid_t *g, int i, int j) {
  return (ptrdiff_t)(j + GHOST) * g->sx + i + GHOST;
}

/* Txz, Tyz on the edges below plane k; k = 0 applies the wall model, k = nz a free-slip lid. */
static void vertical_edges(const grid_t *g, const vl_config *c, int k, const real *u, const real *v, const real *w,
                           const real *nu, real *restrict txz, real *restrict tyz) {
  const ptrdiff_t sx = g->sx, sxy = g->sxy;
  const real ix = g->rdx, iy = g->rdy;
  if (k == g->nz) {
    memset(txz, 0, (size_t)sxy * sizeof(real));
    memset(tyz, 0, (size_t)sxy * sizeof(real));
    return;
  }
  real cd = 0;
  if (k == 0 && c->z0 > 0) {
    real a = 0.4f / logf(g->zc[0] / (real)c->z0);
    cd = a * a;
  }
  real iz = k ? g->rdzw[k] : 0;
  for (int j = 0; j <= g->ny; j++) {
    ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
    if (k == 0) {
#pragma GCC ivdep
      for (int i = 0; i <= g->nx; i++) {
        ptrdiff_t m = o + i;
        real vu = .25f * (v[m] + v[m - 1] + v[m + sx] + v[m + sx - 1]);
        real uv = .25f * (u[m] + u[m + 1] + u[m - sx] + u[m + 1 - sx]);
        txz[q + i] = -cd * sqrtf(u[m] * u[m] + vu * vu) * u[m];
        tyz[q + i] = -cd * sqrtf(v[m] * v[m] + uv * uv) * v[m];
      }
    } else {
#pragma GCC ivdep
      for (int i = 0; i <= g->nx; i++) {
        ptrdiff_t m = o + i;
        real nx_ = .25f * (nu[m] + nu[m - 1] + nu[m - sxy] + nu[m - sxy - 1]);
        real ny_ = .25f * (nu[m] + nu[m - sx] + nu[m - sxy] + nu[m - sxy - sx]);
        txz[q + i] = .25f * (w[m] + w[m - 1]) * (u[m] + u[m - sxy]) -
                     nx_ * ((u[m] - u[m - sxy]) * iz + (w[m] - w[m - 1]) * ix);
        tyz[q + i] = .25f * (w[m] + w[m - sx]) * (v[m] + v[m - sxy]) -
                     ny_ * ((v[m] - v[m - sxy]) * iz + (w[m] - w[m - sx]) * iy);
      }
    }
  }
}

static void centre_tensor(const grid_t *g, int k, const real *u, const real *v, const real *w, const real *nu,
                          real *restrict txx, real *restrict tyy, real *restrict tzz) {
  const ptrdiff_t sx = g->sx, sxy = g->sxy;
  const real ix = g->rdx, iy = g->rdy, rz = g->rdzc[k];
  for (int j = -1; j < g->ny; j++) {
    ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
#pragma GCC ivdep
    for (int i = -1; i < g->nx; i++) {
      ptrdiff_t m = o + i;
      real uc = .5f * (u[m] + u[m + 1]), vc = .5f * (v[m] + v[m + sx]), wc = .5f * (w[m] + w[m + sxy]);
      txx[q + i] = uc * uc - 2 * nu[m] * (u[m + 1] - u[m]) * ix;
      tyy[q + i] = vc * vc - 2 * nu[m] * (v[m + sx] - v[m]) * iy;
      tzz[q + i] = wc * wc - 2 * nu[m] * (w[m + sxy] - w[m]) * rz;
    }
  }
}

void advance_momentum(const grid_t *g, const vl_config *c, workspace_t *ws, real h, const real *u, const real *v,
                      const real *w, const real *b, const real *p, const real *nu, const real *u0, const real *v0,
                      const real *w0, real *un, real *vn, real *wn) {
  const ptrdiff_t sx = g->sx, sxy = g->sxy;
  const real ix = g->rdx, iy = g->rdy, gb = .5f * (real)c->gbeta, fx = (real)c->force_x;
  real *txx = ws->plane[0], *tyy = ws->plane[1], *tzz = ws->plane[2], *txy = ws->plane[3];
  real *xzl = ws->plane[4], *yzl = ws->plane[5], *xzu = ws->plane[6], *yzu = ws->plane[7], *zzl = ws->plane[8];
  vertical_edges(g, c, 0, u, v, w, nu, xzl, yzl);
  for (int k = 0; k < g->nz; k++) {
    const real rz = g->rdzc[k], rw = k ? g->rdzw[k] : 0;
    vertical_edges(g, c, k + 1, u, v, w, nu, xzu, yzu);
    centre_tensor(g, k, u, v, w, nu, txx, tyy, tzz);
    for (int j = 0; j <= g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
#pragma GCC ivdep
      for (int i = 0; i <= g->nx; i++) {
        ptrdiff_t m = o + i;
        real ne = .25f * (nu[m] + nu[m - 1] + nu[m - sx] + nu[m - sx - 1]);
        txy[q + i] = .25f * (u[m] + u[m - sx]) * (v[m] + v[m - 1]) -
                     ne * ((u[m] - u[m - sx]) * iy + (v[m] - v[m - 1]) * ix);
      }
    }
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k), q = in_plane(g, 0, j);
#pragma GCC ivdep
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t m = o + i, n = q + i;
        un[m] = u0[m] + h * (fx - (txx[n] - txx[n - 1] + p[m] - p[m - 1]) * ix - (txy[n + sx] - txy[n]) * iy -
                             (xzu[n] - xzl[n]) * rz);
        vn[m] = v0[m] + h * (-(txy[n + 1] - txy[n]) * ix - (tyy[n] - tyy[n - sx] + p[m] - p[m - sx]) * iy -
                             (yzu[n] - yzl[n]) * rz);
      }
      if (k) {
#pragma GCC ivdep
        for (int i = 0; i < g->nx; i++) {
          ptrdiff_t m = o + i, n = q + i;
          wn[m] = w0[m] + h * (gb * (b[m] + b[m - sxy]) - (xzl[n + 1] - xzl[n]) * ix - (yzl[n + sx] - yzl[n]) * iy -
                               (tzz[n] - zzl[n] + p[m] - p[m - sxy]) * rw);
        }
      } else {
        memset(wn + o, 0, (size_t)g->nx * sizeof(real));
      }
    }
    real *s = xzl;
    xzl = xzu, xzu = s;
    s = yzl, yzl = yzu, yzu = s;
    s = tzz, tzz = zzl, zzl = s;
  }
}
