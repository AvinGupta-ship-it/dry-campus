/* Subgrid-scale eddy viscosity at cell centres. */
#include "kernel.h"
#include <math.h>

/* Closure 0: Smagorinsky with length min(C_s D, 0.4 (z + z0)) and stability factor (1 - Ri/Ri_c)^1/2.
 * Closure 3: the same without the stability factor.
 * Closure 1: anisotropic minimum dissipation (Rozema et al., 2015) without the buoyancy term. */
void eddy_viscosity(const grid_t *g, const vl_config *c, const real *u, const real *v, const real *w,
                    const real *b, real *nu) {
  if (c->closure == 2) {
    for (size_t m = 0; m < g->n; m++)
      nu[m] = (real)c->smagorinsky;
    return;
  }
  const ptrdiff_t sx = g->sx, sxy = g->sxy;
  const real ix = g->rdx, iy = g->rdy, gb = c->closure == 3 ? 0 : (real)c->gbeta;
  for (int k = 0; k < g->nz; k++) {
    ptrdiff_t up = k < g->nz - 1 ? sxy : 0, dn = k ? sxy : 0;
    real zu = g->zc[k < g->nz - 1 ? k + 1 : k], zd = g->zc[k ? k - 1 : k];
    real iz = 1 / (zu - zd), rz = g->rdzc[k];
    real len = (real)c->smagorinsky * cbrtf(g->dx * g->dy * g->dzc[k]);
    real wall = 0.4f * (g->zc[k] + (real)c->z0);
    len = len < wall ? len : wall;
    real l2 = len * len;
    real cx = (real)c->smagorinsky * g->dx * g->dx, cy = (real)c->smagorinsky * g->dy * g->dy,
         cz = (real)c->smagorinsky * g->dzc[k] * g->dzc[k];
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k);
#pragma GCC ivdep
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t m = o + i;
        real ux = (u[m + 1] - u[m]) * ix, vy = (v[m + sx] - v[m]) * iy, wz = (w[m + sxy] - w[m]) * rz;
        real uy = .25f * iy * (u[m + sx] + u[m + 1 + sx] - u[m - sx] - u[m + 1 - sx]);
        real vx = .25f * ix * (v[m + 1] + v[m + 1 + sx] - v[m - 1] - v[m - 1 + sx]);
        real uz = .5f * iz * (u[m + up] + u[m + 1 + up] - u[m - dn] - u[m + 1 - dn]);
        real vz = .5f * iz * (v[m + up] + v[m + sx + up] - v[m - dn] - v[m + sx - dn]);
        real wx = .25f * ix * (w[m + 1] + w[m + 1 + sxy] - w[m - 1] - w[m - 1 + sxy]);
        real wy = .25f * iy * (w[m + sx] + w[m + sx + sxy] - w[m - sx] - w[m - sx + sxy]);
        real sxy2 = uy + vx, sxz2 = uz + wx, syz2 = vz + wy;
        real visc;
        if (c->closure == 0 || c->closure == 3) {
          real s2 = 2 * (ux * ux + vy * vy + wz * wz) + sxy2 * sxy2 + sxz2 * sxz2 + syz2 * syz2 + 1e-8f;
          real n2 = gb * iz * (b[m + up] - b[m - dn]);
          real f = s2 - (n2 > 0 ? 4 * n2 : 2 * n2);
          f = f > 0 ? f : 0;
          f = f < 9 * s2 ? f : 9 * s2;
          visc = l2 * sqrtf(f);
        } else {
          real xx = cx * ux * ux + cy * uy * uy + cz * uz * uz, yy = cx * vx * vx + cy * vy * vy + cz * vz * vz,
               zz = cx * wx * wx + cy * wy * wy + cz * wz * wz;
          real xy = cx * ux * vx + cy * uy * vy + cz * uz * vz, xz = cx * ux * wx + cy * uy * wy + cz * uz * wz,
               yz = cx * vx * wx + cy * vy * wy + cz * vz * wz;
          real num = -(xx * ux + yy * vy + zz * wz + xy * sxy2 + xz * sxz2 + yz * syz2);
          real den = ux * ux + uy * uy + uz * uz + vx * vx + vy * vy + vz * vz + wx * wx + wy * wy + wz * wz;
          num = num > 0 ? num : 0;
          visc = num / (den + 1e-8f);
        }
        nu[m] = visc + 1e-5f;
      }
    }
  }
  halo_xy(g, nu);
  ghost_z(g, nu);
}
