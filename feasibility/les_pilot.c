/*
 * Pilot large-eddy simulation of a dry heat-rejection array.
 *
 * Filtered Boussinesq equations on a staggered grid, periodic in x and y, with a fringe
 * zone over the last 20 percent of x that restores the mean logarithmic wind profile and
 * removes heat. Central momentum advection, Koren-limited scalar advection, Smagorinsky
 * closure with a Richardson-number correction, three-stage Runge-Kutta, FFT/tridiagonal
 * pressure solver. Units are strips: air enters the lower cell layer from the lanes,
 * is heated by DT0 in the casing, and leaves upward at a prescribed velocity.
 *
 * Build: gcc -O3 -march=native -ffast-math -o les_pilot les_pilot.c -lfftw3f -lm
 * Usage: les_pilot q[kW/m2] U10[m/s] L[m] W[m, 0 = infinite span] H[m] averaging[s] tag
 *                  [DT0 K] [grid factor] [lane width m]
 *
 * Exploratory use only: one grid, one averaging window, no grid study.
 */
#include <fftw3.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define G 2
static int nx = 192, ny = 64, nz = 56, sx, sxy;
static float dx = 2, dy = 2, dz0 = 1.5;
#define I(i, j, k) (((k) + 1) * (size_t)sxy + ((j) + G) * (size_t)sx + (i) + G)
static float *zc, *dzc, *rdzc, *rdzw, *dzw, *Lm;
static float *u, *v, *w, *t, *u0, *v0, *w0, *t0, *fu, *fv, *fw, *ft, *nu, *src, *Mu, *Mv, *Mw, *Sw, *Tw, *pr;
static float *p;
static fftwf_complex *ph;
static fftwf_plan pf, pb;
static float *cpA, *denA;
static float z0 = 0.1f, gb = 9.81f / 313.0f, wfan = 0;
static void halo(float *a) {
  for (int k = -1; k <= nz; k++) {
    if (k >= 0 && k < nz)
      for (int j = 0; j < ny; j++)
        for (int g = 1; g <= G; g++) {
          a[I(-g, j, k)] = a[I(nx - g, j, k)];
          a[I(nx - 1 + g, j, k)] = a[I(g - 1, j, k)];
        }
    if (k >= 0 && k < nz)
      for (int g = 1; g <= G; g++) {
        memcpy(&a[I(-G, -g, k)], &a[I(-G, ny - g, k)], sx * 4);
        memcpy(&a[I(-G, ny - 1 + g, k)], &a[I(-G, g - 1, k)], sx * 4);
      }
  }
}
static void zg(float *a) {
  memcpy(&a[I(-G, -G, -1)], &a[I(-G, -G, 0)], sxy * 4);
  memcpy(&a[I(-G, -G, nz)], &a[I(-G, -G, nz - 1)], sxy * 4);
}
static void zw(float *a) {
  memset(&a[I(-G, -G, -1)], 0, sxy * 4);
  memset(&a[I(-G, -G, 0)], 0, sxy * 4);
  memset(&a[I(-G, -G, nz)], 0, sxy * 4);
}
static void project(float dt, int reps) {
  size_t N = (size_t)sxy * (nz + 2);
  for (int rep = 0; rep < reps; rep++) {
    for (size_t m = 0; m < N; m++) {
      u[m] *= Mu[m];
      v[m] *= Mv[m];
      w[m] = w[m] * Mw[m] + Sw[m];
    }
    halo(u);
    halo(v);
    halo(w);
    zw(w);
    float idx = 1 / (dx * dt), idy = 1 / (dy * dt);
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ny; j++) {
        float *q = p + ((size_t)k * ny + j) * nx;
        size_t m = I(0, j, k);
        float idz = rdzc[k] / dt;
        for (int i = 0; i < nx; i++)
          q[i] = (u[m + i + 1] - u[m + i]) * idx + (v[m + i + sx] - v[m + i]) * idy +
                 (w[m + i + sxy] - w[m + i]) * idz;
      }
    fftwf_execute(pf);
    int nh = nx / 2 + 1;
    size_t nn = (size_t)nh * ny;
    for (int k = 0; k < nz; k++) {
      float a = k ? rdzc[k] * rdzw[k] : 0;
      fftwf_complex *P = ph + k * nn, *Q = P - nn;
      float *dn = denA + k * nn;
      if (!k)
        for (size_t m = 0; m < nn; m++) {
          P[m][0] *= dn[m];
          P[m][1] *= dn[m];
        }
      else
        for (size_t m = 0; m < nn; m++) {
          P[m][0] = (P[m][0] - a * Q[m][0]) * dn[m];
          P[m][1] = (P[m][1] - a * Q[m][1]) * dn[m];
        }
    }
    for (int k = nz - 2; k >= 0; k--) {
      fftwf_complex *P = ph + k * nn, *Q = P + nn;
      float *c = cpA + k * nn;
      for (size_t m = 0; m < nn; m++) {
        P[m][0] -= c[m] * Q[m][0];
        P[m][1] -= c[m] * Q[m][1];
      }
    }
    fftwf_execute(pb);
    float s = 1.0f / (nx * ny);
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ny; j++) {
        float *q = p + ((size_t)k * ny + j) * nx;
        float *o = &pr[I(0, j, k)];
        for (int i = 0; i < nx; i++)
          o[i] = q[i] * s;
      }
    halo(pr);
    float a = dt / dx, b = dt / dy;
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ny; j++) {
        size_t m = I(0, j, k);
        float cz = k ? dt * rdzw[k] : 0;
        for (int i = 0; i < nx; i++) {
          size_t n = m + i;
          u[n] -= a * (pr[n] - pr[n - 1]);
          v[n] -= b * (pr[n] - pr[n - sx]);
          w[n] -= cz * (pr[n] - pr[n - sxy]);
        }
      }
    halo(u);
    halo(v);
    halo(w);
    zw(w);
    zg(u);
    zg(v);
  }
}
static void sgs(void) {
  float ix = 1 / dx, iy = 1 / dy;
  for (int k = 0; k < nz; k++) {
    float l2 = Lm[k] * Lm[k];
    int ku = k < nz - 1, kd = k > 0;
    float iz = 1 / ((ku ? zc[k + 1] : zc[k]) - (kd ? zc[k - 1] : zc[k]));
    size_t U = ku ? sxy : 0, D = kd ? sxy : 0;
    for (int j = 0; j < ny; j++) {
      size_t m0 = I(0, j, k);
#pragma GCC ivdep
      for (int i = 0; i < nx; i++) {
        size_t m = m0 + i;
        float ux = (u[m + 1] - u[m]) * ix, vy = (v[m + sx] - v[m]) * iy, wz = (w[m + sxy] - w[m]) * rdzc[k];
        float uz = .5f * iz * (u[m + U] + u[m + 1 + U] - u[m - D] - u[m + 1 - D]),
              vz = .5f * iz * (v[m + U] + v[m + sx + U] - v[m - D] - v[m + sx - D]),
              uy = .25f * iy * (u[m + sx] + u[m + 1 + sx] - u[m - sx] - u[m + 1 - sx]),
              vx = .25f * ix * (v[m + 1] + v[m + 1 + sx] - v[m - 1] - v[m - 1 + sx]);
        float wx = .25f * ix * (w[m + 1] + w[m + 1 + sxy] - w[m - 1] - w[m - 1 + sxy]),
              wy = .25f * iy * (w[m + sx] + w[m + sx + sxy] - w[m - sx] - w[m - sx + sxy]);
        float a = uy + vx, b = uz + wx, c = vz + wy;
        float S2 = 2 * (ux * ux + vy * vy + wz * wz) + a * a + b * b + c * c + 1e-8f;
        float N2 = gb * iz * (t[m + U] - t[m - D]);
        float s = S2 - (N2 > 0 ? 4 * N2 : 2 * N2);
        s = s > 0 ? s : 0;
        s = s < 9 * S2 ? s : 9 * S2;
        nu[m] = l2 * sqrtf(s) + 1e-4f;
      }
    }
  }
  halo(nu);
  zg(nu);
}
static inline float kor(float a, float b, float c) {
  float d = c - b, e = b - a;
  float se = e > 0 ? 1.f : -1.f;
  float r = d * se, ae = e * se;
  float x = fminf(2 * r, fminf((ae + 2 * r) * (1 / 3.f), 2 * ae));
  x = x > 0 ? x : 0;
  return b + .5f * se * x;
}
static void rhs(void) {
  sgs();
  halo(t);
  zg(t);
  size_t N = (size_t)sxy * (nz + 2);
  memset(ft, 0, N * 4);
  float ix = 1 / dx, iy = 1 / dy;
  float Cd = powf(0.4f / logf(zc[0] / z0), 2);
  static float *Fx, *Fy, *Fz;
  if (!Fx) {
    Fx = calloc(N, 4);
    Fy = calloc(N, 4);
    Fz = calloc(N, 4);
  }
  for (int k = 0; k < nz; k++) {
    float rz = rdzc[k], zu = (k < nz - 1) ? rdzw[k + 1] : 0, zd = k ? rdzw[k] : 0;
    float top = k < nz - 1 ? 1 : 0, bot = k ? 1 : 0;
    for (int j = 0; j < ny; j++) {
      size_t m0 = I(0, j, k);
#pragma GCC ivdep
      for (int i = 0; i < nx; i++) {
        size_t m = m0 + i;
        float um = u[m], vm = v[m];
        float nc = nu[m], nW = nu[m - 1], nS = nu[m - sx];
        float ue = .5f * (um + u[m + 1]), uw = .5f * (um + u[m - 1]);
        float a = -(ue * ue - uw * uw) * ix;
        float vn = .5f * (v[m + sx] + v[m + sx - 1]), vs = .5f * (vm + v[m - 1]);
        a -= .5f * (vn * (um + u[m + sx]) - vs * (um + u[m - sx])) * iy;
        a += 2 * (nc * (u[m + 1] - um) - nW * (um - u[m - 1])) * ix * ix;
        float nn = .25f * (nc + nW + nu[m + sx] + nu[m + sx - 1]),
              ns = .25f * (nc + nW + nS + nu[m - sx - 1]);
        a += (nn * ((u[m + sx] - um) * iy + (v[m + sx] - v[m + sx - 1]) * ix) -
              ns * ((um - u[m - sx]) * iy + (vm - v[m - 1]) * ix)) *
             iy;
        float wt = .25f * (w[m + sxy] + w[m + sxy - 1]) * (um + u[m + sxy]) * top,
              tt = top * .25f * (nc + nW + nu[m + sxy] + nu[m + sxy - 1]) *
                   ((u[m + sxy] - um) * zu + (w[m + sxy] - w[m + sxy - 1]) * ix);
        float wb = bot * .25f * (w[m] + w[m - 1]) * (um + u[m - sxy]),
              tb = bot * .25f * (nc + nW + nu[m - sxy] + nu[m - sxy - 1]) *
                   ((um - u[m - sxy]) * zd + (w[m] - w[m - 1]) * ix);
        float vv = .25f * (vm + v[m - 1] + v[m + sx] + v[m + sx - 1]);
        tb += (1 - bot) * Cd * sqrtf(um * um + vv * vv) * um;
        fu[m] = a + (tt - tb - wt + wb) * rz;
        float ve = .25f * (u[m + 1] + u[m + 1 - sx]) * (vm + v[m + 1]),
              vw = .25f * (um + u[m - sx]) * (vm + v[m - 1]);
        a = -(ve - vw) * ix;
        vn = .5f * (vm + v[m + sx]);
        vs = .5f * (vm + v[m - sx]);
        a -= (vn * vn - vs * vs) * iy;
        a += 2 * (nc * (v[m + sx] - vm) - nS * (vm - v[m - sx])) * iy * iy;
        float ne = .25f * (nc + nS + nu[m + 1] + nu[m + 1 - sx]), nw = .25f * (nc + nS + nW + nu[m - 1 - sx]);
        a += (ne * ((v[m + 1] - vm) * ix + (u[m + 1] - u[m + 1 - sx]) * iy) -
              nw * ((vm - v[m - 1]) * ix + (um - u[m - sx]) * iy)) *
             ix;
        wt = top * .25f * (w[m + sxy] + w[m + sxy - sx]) * (vm + v[m + sxy]);
        tt = top * .25f * (nc + nS + nu[m + sxy] + nu[m + sxy - sx]) *
             ((v[m + sxy] - vm) * zu + (w[m + sxy] - w[m + sxy - sx]) * iy);
        wb = bot * .25f * (w[m] + w[m - sx]) * (vm + v[m - sxy]);
        tb = bot * .25f * (nc + nS + nu[m - sxy] + nu[m - sxy - sx]) *
             ((vm - v[m - sxy]) * zd + (w[m] - w[m - sx]) * iy);
        float uu = .25f * (um + u[m + 1] + u[m - sx] + u[m + 1 - sx]);
        tb += (1 - bot) * Cd * sqrtf(vm * vm + uu * uu) * vm;
        fv[m] = a + (tt - tb - wt + wb) * rz;
        float wm = w[m], nb = nu[m - sxy];
        float we = .25f * (u[m + 1] + u[m + 1 - sxy]) * (wm + w[m + 1]),
              ww = .25f * (um + u[m - sxy]) * (wm + w[m - 1]);
        a = -(we - ww) * ix;
        float wn = .25f * (v[m + sx] + v[m + sx - sxy]) * (wm + w[m + sx]),
              ws = .25f * (vm + v[m - sxy]) * (wm + w[m - sx]);
        a -= (wn - ws) * iy;
        float wu = .5f * (wm + w[m + sxy]), wd = .5f * (wm + w[m - sxy]);
        a -= (wu * wu - wd * wd) * zd;
        a += 2 * (nc * (w[m + sxy] - wm) * rz - nb * (wm - w[m - sxy]) * (k ? rdzc[k - 1] : 0)) * zd;
        ne = .25f * (nc + nb + nu[m + 1] + nu[m + 1 - sxy]);
        nw = .25f * (nc + nb + nW + nu[m - 1 - sxy]);
        a += (ne * ((w[m + 1] - wm) * ix + (u[m + 1] - u[m + 1 - sxy]) * zd) -
              nw * ((wm - w[m - 1]) * ix + (um - u[m - sxy]) * zd)) *
             ix;
        nn = .25f * (nc + nb + nu[m + sx] + nu[m + sx - sxy]);
        ns = .25f * (nc + nb + nS + nu[m - sx - sxy]);
        a += (nn * ((w[m + sx] - wm) * iy + (v[m + sx] - v[m + sx - sxy]) * zd) -
              ns * ((wm - w[m - sx]) * iy + (vm - v[m - sxy]) * zd)) *
             iy;
        fw[m] = (a + gb * .5f * (t[m] + t[m - sxy])) * bot;
        float tm = t[m];
        float fp = kor(t[m - 2], t[m - 1], tm), fmn = kor(t[m + 1], tm, t[m - 1]);
        Fx[m] = Mu[m] * ((um > 0 ? um * fp : um * fmn) - (nc + nW) * (tm - t[m - 1]) * ix);
        fp = kor(t[m - 2 * sx], t[m - sx], tm);
        fmn = kor(t[m + sx], tm, t[m - sx]);
        Fy[m] = Mv[m] * ((vm > 0 ? vm * fp : vm * fmn) - (nc + nS) * (tm - t[m - sx]) * iy);
        float tdd = t[k > 1 ? m - 2 * sxy : (k ? m - sxy : m)];
        fp = kor(tdd, t[m - sxy], tm);
        fmn = kor(t[m + sxy], tm, t[m - sxy]);
        Fz[m] = bot * ((wm > 0 ? wm * fp : wm * fmn) * (Mw[m] + Tw[m]) -
                       Mw[m] * (nc + nb) * (tm - t[m - sxy]) * zd);
      }
    }
  }
  halo(Fx);
  halo(Fy);
  memset(&Fz[I(-G, -G, nz)], 0, sxy * 4);
  memset(&Fz[I(-G, -G, 0)], 0, sxy * 4);
  for (int k = 0; k < nz; k++)
    for (int j = 0; j < ny; j++) {
      size_t m0 = I(0, j, k);
      for (int i = 0; i < nx; i++) {
        size_t m = m0 + i;
        ft[m] =
            (Fx[m] - Fx[m + 1]) * ix + (Fy[m] - Fy[m + sx]) * iy + (Fz[m] - Fz[m + sxy]) * rdzc[k] + src[m];
      }
    }
}
int main(int c, char **a) {
  float q = atof(a[1]) * 1e3, U10 = atof(a[2]), L = atof(a[3]), W = atof(a[4]), H = atof(a[5]),
        Tav = atof(a[6]);
  char *tag = a[7];
  float DT0 = c > 8 ? atof(a[8]) : 12, rs = c > 9 ? atof(a[9]) : 1;
  float lane = c > 10 ? atof(a[10]) : 4;
  dx *= rs;
  dy *= rs;
  dz0 *= rs;
  nx = (int)(nx / rs + .5);
  ny = (int)(ny / rs + .5);
  nz = (int)(nz + (rs < 1 ? 20 : rs > 1 ? -8 : 0));
  sx = nx + 2 * G;
  sxy = sx * (ny + 2 * G);
  size_t N = (size_t)sxy * (nz + 2);
  zc = calloc(nz, 4);
  dzc = calloc(nz, 4);
  rdzc = calloc(nz, 4);
  rdzw = calloc(nz + 1, 4);
  dzw = calloc(nz + 1, 4);
  Lm = calloc(nz, 4);
  float z = 0, d = dz0;
  for (int k = 0; k < nz; k++) {
    dzc[k] = d;
    zc[k] = z + d / 2;
    z += d;
    rdzc[k] = 1 / d;
    if (z > 25)
      d = fminf(d * 1.07f, 10);
  }
  for (int k = 1; k < nz; k++) {
    dzw[k] = zc[k] - zc[k - 1];
    rdzw[k] = 1 / dzw[k];
  }
  for (int k = 0; k < nz; k++) {
    float D = cbrtf(dx * dy * dzc[k]);
    Lm[k] = fminf(.13f * D, .4f * (zc[k] + z0));
  }
  float **al[] = {&u,  &v,  &w,  &t,   &u0, &v0, &w0, &t0, &fu, &fv,
                  &fw, &ft, &nu, &src, &Mu, &Mv, &Mw, &Sw, &Tw, &pr};
  for (int i = 0; i < 20; i++)
    *al[i] = aligned_alloc(64, ((N * 4) / 64 + 1) * 64), memset(*al[i], 0, N * 4);
  p = fftwf_malloc((size_t)nx * ny * nz * 4);
  int nh = nx / 2 + 1;
  size_t nn = (size_t)nh * ny;
  ph = fftwf_malloc(nn * nz * 8);
  int dm[2] = {ny, nx};
  pf = fftwf_plan_many_dft_r2c(2, dm, nz, p, NULL, 1, ny * nx, ph, NULL, 1, ny * nh, FFTW_MEASURE);
  pb = fftwf_plan_many_dft_c2r(2, dm, nz, ph, NULL, 1, ny * nh, p, NULL, 1, ny * nx, FFTW_MEASURE);
  cpA = calloc(nn * nz, 4);
  denA = calloc(nn * nz, 4);
  for (int j = 0; j < ny; j++)
    for (int i = 0; i < nh; i++) {
      double lam = -((2 - 2 * cos(2 * M_PI * i / nx)) / dx / dx + (2 - 2 * cos(2 * M_PI * j / ny)) / dy / dy),
             pc = 0;
      for (int k = 0; k < nz; k++) {
        double A = k ? rdzc[k] * rdzw[k] : 0, C = k < nz - 1 ? rdzc[k] * rdzw[k + 1] : 0, b = lam - A - C;
        if (!i && !j && !k)
          b -= 1;
        double den = b - A * pc;
        denA[k * nn + j * nh + i] = 1 / den;
        pc = C / den;
        cpA[k * nn + j * nh + i] = pc;
      }
    }
  for (size_t m = 0; m < N; m++)
    Mu[m] = Mv[m] = Mw[m] = 1;
  float us = .4f * U10 / logf(10 / z0);
  float *Ut = calloc(nz, 4);
  for (int k = 0; k < nz; k++)
    Ut[k] = us / .4f * logf(zc[k] / z0);
  int kH = (int)(H / dz0 + .5f), kin = (int)(1.5f / dz0 + .5f);
  if (kin < 1)
    kin = 1;
  int s = (int)(4 / dx + .5f), sl = (int)(lane / dx + .5f), ia = (int)(80 / dx + .5f),
      na = (int)(L / dx + .5f);
  int jw = W > 0 ? (int)(W / dy + .5f) : ny, ja = (ny - jw) / 2;
  int pd = (int)(6 / dx + .5f);
  float rcp = 1107;
  float phi = (float)s / (s + sl);
  wfan = q / (rcp * DT0 * phi);
  float qv = q / (rcp * phi * dz0 * kin);
  char *fan = calloc(N, 1), *sol = calloc(N, 1);
  int nf = 0;
  for (int k = 0; k < nz; k++)
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nx; i++) {
        size_t m = I(i, j, k);
        if (k < kH && i >= ia - pd && i < ia + na + pd && (W <= 0 || (j >= ja - pd && j < ja + jw + pd)))
          sol[m] = 1;
        if (i >= ia && i < ia + na && ((i - ia) % (s + sl)) < s && j >= ja && j < ja + jw && k >= kH &&
            k < kH + 2 * kin) {
          fan[m] = k < kH + kin ? 1 : 2;
          if (k == kH)
            nf++;
        }
      }
  for (int k = 0; k < nz; k++)
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nx; i++) {
        size_t m = I(i, j, k);
        size_t mW = I((i + nx - 1) % nx, j, k), mS = I(i, (j + ny - 1) % ny, k), mB = k ? I(i, j, k - 1) : m;
        if (sol[m] || sol[mW])
          Mu[m] = 0;
        if (sol[m] || sol[mS])
          Mv[m] = 0;
        if (k && (sol[m] || sol[mB]))
          Mw[m] = 0;
        if ((fan[m] == 2) != (fan[mW] == 2))
          Mu[m] = 0;
        if ((fan[m] == 2) != (fan[mS] == 2))
          Mv[m] = 0;
        if (fan[m] == 2)
          src[m] = qv;
        if (k && (fan[m] == 2 || fan[mB] == 2)) {
          Mw[m] = 0;
          Sw[m] = wfan;
          Tw[m] = 1;
        }
      }
  halo(Mu);
  halo(Mv);
  halo(Mw);
  srand(1);
  for (int k = 0; k < nz; k++)
    for (int j = 0; j < ny; j++)
      for (int i = 0; i < nx; i++) {
        size_t m = I(i, j, k);
        float e = zc[k] < 80 ? 2 * us : .2f * us;
        u[m] = Ut[k] + e * (rand() / (float)RAND_MAX - .5f) * 2;
        v[m] = e * (rand() / (float)RAND_MAX - .5f) * 2;
        w[m] = k ? e * (rand() / (float)RAND_MAX - .5f) : 0;
      }
  project(1, 2);
  double tm = 0, Tft = nx * dx / fmaxf(U10, 1), Tsp = fmax(2.0 * Tft, 150), Te = Tsp + Tav, ac = 0, aT = 0,
         a2 = 0;
  int step = 0;
  double *row = calloc(na, 8), dn[4] = {0}, um10 = 0, lnw = 0;
  int i0 = (int)(.8 * nx);
  double budget = 0;
  while (tm < Te) {
    float cm = 0;
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ny; j++) {
        size_t m0 = I(0, j, k);
        for (int i = 0; i < nx; i++) {
          size_t m = m0 + i;
          float cc = fabsf(u[m]) / dx + fabsf(v[m]) / dy + fabsf(w[m]) * rdzc[k];
          cm = cc > cm ? cc : cm;
        }
      }
    float dt = .9f / cm;
    if (!(cm < 1e4f)) {
      printf("%s blowup\n", tag);
      return 1;
    }
    memcpy(u0, u, N * 4);
    memcpy(v0, v, N * 4);
    memcpy(w0, w, N * 4);
    memcpy(t0, t, N * 4);
    float cf[3] = {1 / 3.f, .5f, 1};
    for (int r = 0; r < 3; r++) {
      rhs();
      float h = dt * cf[r];
      for (size_t m = 0; m < N; m++) {
        u[m] = u0[m] + h * fu[m];
        v[m] = v0[m] + h * fv[m];
        w[m] = w0[m] + h * fw[m];
        t[m] = t0[m] + h * ft[m];
      }
      project(h, r == 2 ? 2 : 1);
    }
    for (int k = 0; k < nz; k++) {
      double mu = 0, mv = 0;
      for (int j = 0; j < ny; j++)
        for (int i = i0; i < nx; i++) {
          mu += u[I(i, j, k)];
          mv += v[I(i, j, k)];
        }
      int ct = ny * (nx - i0);
      mu /= ct;
      mv /= ct;
      for (int i = i0; i < nx; i++) {
        float lam = powf(sinf(M_PI * (i - i0) / (float)(nx - i0)), 2), rr = 1 - expf(-dt * lam * 20 / Tft);
        for (int j = 0; j < ny; j++) {
          size_t m = I(i, j, k);
          t[m] *= 1 - fminf(1, 3 * rr);
          u[m] += rr * (Ut[k] - mu);
          v[m] -= rr * mv;
          if (zc[k] > 100)
            w[m] *= 1 - rr;
        }
      }
    }
    halo(u);
    halo(v);
    halo(w);
    tm += dt;
    step++;
    if (tm > Tsp) {
      double sm = 0;
      for (int ii = 0; ii < na; ii++) {
        if (ii % (s + sl) >= s)
          continue;
        double r = 0;
        for (int k = kH; k < kH + kin; k++)
          for (int j = ja; j < ja + jw; j++)
            r += t[I(ia + ii, j, k)];
        sm += r;
        row[ii] += r / (jw * kin) * dt;
      }
      sm /= (double)nf * kin;
      ac += sm * dt;
      a2 += sm * sm * dt;
      aT += dt;
      float xs[4] = {20, 60, 100, 150};
      for (int e = 0; e < 4; e++) {
        int i = ia + na + (int)(xs[e] / dx);
        if (i < i0) {
          double r = 0;
          for (int j = ja; j < ja + jw; j++)
            r += t[I(i, j, 1)];
          dn[e] += r / jw * dt;
        }
      }
      double r = 0;
      int k10 = 0;
      while (zc[k10] < 10)
        k10++;
      for (int j = 0; j < ny; j++)
        r += u[I(10, j, k10)];
      um10 += r / ny * dt;
      double hf = 0;
      int ib = ia + na + (int)(40 / dx);
      for (int k = 0; k < nz; k++)
        for (int j = 0; j < ny; j++)
          hf += u[I(ib, j, k)] * .5 * (t[I(ib, j, k)] + t[I(ib - 1, j, k)]) * dzc[k] * dy;
      budget += hf * dt;
    }
  }
  double mx = 0;
  for (int i = 0; i < na; i++)
    if (row[i] / aT > mx)
      mx = row[i] / aT;
  double B = 9.81 * q * L / 313 / rcp;
  double Qk = q / rcp * phi * 0 + (double)nf * dx * dy * q / rcp / phi;
  printf("%s q=%.1f U10=%.2f Usim=%.2f L=%.0f W=%.0f H=%.0f DT0=%.0f lane=%.0f rs=%.2f wfan=%.2f B13=%.3f "
         "Lam=%.3f dTm=%.3f sd=%.3f dTmax=%.3f dn=%.3f,%.3f,%.3f,%.3f heatflux/Q=%.3f steps=%d\n",
         tag, q / 1e3, U10, um10 / aT, L, W, H, DT0, lane, rs, wfan, cbrt(B), cbrt(B) / U10, ac / aT,
         sqrt(fmax(0, a2 / aT - pow(ac / aT, 2))), mx, dn[0] / aT, dn[1] / aT, dn[2] / aT, dn[3] / aT,
         budget / aT / Qk, step);
  return 0;
}
