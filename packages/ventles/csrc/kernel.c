/* Time integration of the filtered Boussinesq equations around heat-rejection arrays.
 * Three-stage Runge-Kutta (Wicker and Skamarock, 2002). The stages use the pressure of the previous step and an
 * incremental projection closes the step. */
#include "kernel.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if defined(__SSE__)
#include <xmmintrin.h>
#endif

void halo_xy(const grid_t *g, real *a) {
  const size_t row = (size_t)g->sx * sizeof(real);
  for (int k = 0; k < g->nz; k++) {
    for (int j = 0; j < g->ny; j++) {
      real *r = a + at(g, 0, j, k);
      for (int h = 1; h <= GHOST; h++) {
        r[-h] = r[g->nx - h];
        r[g->nx - 1 + h] = r[h - 1];
      }
    }
    for (int h = 1; h <= GHOST; h++) {
      memcpy(a + at(g, -GHOST, -h, k), a + at(g, -GHOST, g->ny - h, k), row);
      memcpy(a + at(g, -GHOST, g->ny - 1 + h, k), a + at(g, -GHOST, h - 1, k), row);
    }
  }
}

void ghost_z(const grid_t *g, real *a) {
  const size_t plane = (size_t)g->sxy * sizeof(real);
  memcpy(a, a + g->sxy, plane);
  memcpy(a + (g->nz + 1) * g->sxy, a + g->nz * g->sxy, plane);
}

void ghost_w(const grid_t *g, real *w) {
  const size_t plane = (size_t)g->sxy * sizeof(real);
  memset(w, 0, plane);
  memset(w + g->sxy, 0, plane);
  memset(w + (g->nz + 1) * g->sxy, 0, plane);
}

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static real *volume(const grid_t *g) {
  size_t bytes = (g->n * sizeof(real) + 63) / 64 * 64;
  real *a = aligned_alloc(64, bytes);
  if (a)
    memset(a, 0, bytes);
  return a;
}

static void load(const grid_t *g, const float *in, real *a) {
  if (!in)
    return;
  for (int k = 0; k < g->nz; k++)
    for (int j = 0; j < g->ny; j++)
      memcpy(a + at(g, 0, j, k), in + ((size_t)k * g->ny + j) * g->nx, (size_t)g->nx * sizeof(real));
}

static void store(const grid_t *g, const real *a, float *out) {
  if (!out)
    return;
  for (int k = 0; k < g->nz; k++)
    for (int j = 0; j < g->ny; j++)
      memcpy(out + ((size_t)k * g->ny + j) * g->nx, a + at(g, 0, j, k), (size_t)g->nx * sizeof(real));
}

static int mask_init(mask_t *m, const grid_t *g, const vl_config *c) {
  const int nx = g->nx, ny = g->ny, nz = g->nz;
  memset(m, 0, sizeof *m);
  const uint8_t *type = c->cell_type;
  if (!type)
    return 0;
#define TYPE(i, j, k) type[((size_t)(k)*ny + (j)) * nx + (i)]
  for (int k = 0; k < nz; k++)
    for (size_t q = 0; q < (size_t)nx * ny; q++)
      if (type[(size_t)k * nx * ny + q])
        m->top = k + 2;
  if (m->top > nz)
    m->top = nz;
  if (!m->top)
    return 0;
  size_t cells = (size_t)m->top * g->sxy;
  real **planes[4] = {&m->mx, &m->my, &m->mz, &m->mzd};
  for (int a = 0; a < 4; a++) {
    *planes[a] = malloc(cells * sizeof(real));
    if (!*planes[a])
      return 1;
    for (size_t q = 0; q < cells; q++)
      (*planes[a])[q] = 1;
  }
  size_t cap = (size_t)m->top * nx * ny;
  m->iu = malloc(cap * sizeof(int64_t));
  m->iv = malloc(cap * sizeof(int64_t));
  m->iw = malloc(cap * sizeof(int64_t));
  m->vw = malloc(cap * sizeof(real));
  if (!m->iu || !m->iv || !m->iw || !m->vw)
    return 1;
  for (int k = 0; k < m->top; k++)
    for (int j = 0; j <= ny; j++)
      for (int i = 0; i <= nx; i++) {
        int ic = i % nx, jc = j % ny, iw = (i + nx - 1) % nx, js = (j + ny - 1) % ny;
        int t = TYPE(ic, jc, k), tw = TYPE(iw, jc, k), ts = TYPE(ic, js, k), tb = k ? TYPE(ic, jc, k - 1) : 1;
        ptrdiff_t q = (ptrdiff_t)k * g->sxy + (ptrdiff_t)(j + GHOST) * g->sx + i + GHOST;
        int closed_x = t == 1 || tw == 1 || (t == 2) != (tw == 2);
        int closed_y = t == 1 || ts == 1 || (t == 2) != (ts == 2);
        int solid_z = k && (t == 1 || tb == 1), unit_z = k && !solid_z && (t == 2 || tb == 2);
        if (closed_x)
          m->mx[q] = 0;
        if (closed_y)
          m->my[q] = 0;
        if (solid_z)
          m->mz[q] = 0;
        if (unit_z)
          m->mzd[q] = 0;
        if (i < nx && j < ny) {
          int64_t cell = at(g, i, j, k);
          if (closed_x)
            m->iu[m->nu++] = cell;
          if (closed_y)
            m->iv[m->nv++] = cell;
          if (solid_z || unit_z) {
            size_t f = ((size_t)(t == 2 ? k : k - 1) * ny + j) * nx + i;
            m->iw[m->nw] = cell;
            m->vw[m->nw++] = unit_z ? c->w_unit[f] : 0;
          }
        }
      }
#undef TYPE
  return 0;
}

static void mask_free(mask_t *m) {
  free(m->mx);
  free(m->my);
  free(m->mz);
  free(m->mzd);
  free(m->iu);
  free(m->iv);
  free(m->iw);
  free(m->vw);
}

static void mask_apply(const mask_t *m, real *u, real *v, real *w) {
  for (int64_t q = 0; q < m->nu; q++)
    u[m->iu[q]] = 0;
  for (int64_t q = 0; q < m->nv; q++)
    v[m->iv[q]] = 0;
  for (int64_t q = 0; q < m->nw; q++)
    w[m->iw[q]] = m->vw[q];
}

static void project(const grid_t *g, poisson_t *ps, const mask_t *m, real h, real *u, real *v, real *w, real *p,
                    real *d) {
  const ptrdiff_t sx = g->sx, sxy = g->sxy;
  mask_apply(m, u, v, w);
  halo_xy(g, u);
  halo_xy(g, v);
  halo_xy(g, w);
  ghost_w(g, w);
  const real ax = g->rdx / h, ay = g->rdy / h, scale = 1.f / ((real)g->nx * g->ny);
  for (int k = 0; k < g->nz; k++) {
    const real az = g->rdzc[k] / h;
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k);
      float *restrict q = ps->buffer + ((size_t)k * g->ny + j) * g->nx;
#pragma GCC ivdep
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t c = o + i;
        q[i] = (u[c + 1] - u[c]) * ax + (v[c + sx] - v[c]) * ay + (w[c + sxy] - w[c]) * az;
      }
    }
  }
  poisson_solve(ps, g);
  for (int k = 0; k < g->nz; k++)
    for (int j = 0; j < g->ny; j++) {
      const float *restrict q = ps->buffer + ((size_t)k * g->ny + j) * g->nx;
      real *restrict o = d + at(g, 0, j, k);
      for (int i = 0; i < g->nx; i++)
        o[i] = q[i] * scale;
    }
  halo_xy(g, d);
  ghost_z(g, d);
  const real bx = h * g->rdx, by = h * g->rdy;
  for (int k = 0; k < g->nz; k++) {
    const real bz = k ? h * g->rdzw[k] : 0;
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k);
#pragma GCC ivdep
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t c = o + i;
        u[c] -= bx * (d[c] - d[c - 1]);
        v[c] -= by * (d[c] - d[c - sx]);
        w[c] -= bz * (d[c] - d[c - sxy]);
        p[c] += d[c];
      }
    }
  }
  halo_xy(g, u);
  halo_xy(g, v);
  halo_xy(g, w);
  halo_xy(g, p);
  ghost_z(g, u);
  ghost_z(g, v);
  ghost_z(g, p);
  ghost_w(g, w);
}

/* Boundary values of an intermediate stage, whose pressure gradient is that of the previous step. */
static void predict_stage(const grid_t *g, const mask_t *m, real *u, real *v, real *w) {
  mask_apply(m, u, v, w);
  halo_xy(g, u);
  halo_xy(g, v);
  halo_xy(g, w);
  ghost_z(g, u);
  ghost_z(g, v);
  ghost_w(g, w);
}

static double courant_rate(const grid_t *g, const real *u, const real *v, const real *w) {
  real top = 0;
  for (int k = 0; k < g->nz; k++) {
    const real rz = g->rdzc[k];
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k);
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t m = o + i;
        real c = fabsf(u[m]) * g->rdx + fabsf(v[m]) * g->rdy + fabsf(w[m]) * rz;
        top = c > top ? c : top;
      }
    }
  }
  return top;
}

/* Keeps explicit diffusion stable: 4 nu_s (1/dx^2 + 1/dy^2 + 1/dz^2) dt <= 1.5, with nu_s the larger of the momentum
 * and scalar diffusivities. The bound corresponds to mixing between neighbours within about one step. Returns the
 * number of limited cells. */
static int64_t limit_viscosity(const grid_t *g, const vl_config *c, double dt, real *nu) {
  const double inverse = c->prandtl_t < 1 ? 1 / c->prandtl_t : 1;
  int64_t limited = 0;
  for (int k = 0; k < g->nz; k++) {
    const real rz = g->rdzc[k];
    const real cap = (real)(1.5 / (4 * inverse * dt * (g->rdx * g->rdx + g->rdy * g->rdy + rz * rz)));
    int64_t plane = 0;
    for (int j = 0; j < g->ny; j++) {
      real *r = nu + at(g, 0, j, k);
      int32_t row = 0;
      for (int i = 0; i < g->nx; i++) {
        row += r[i] > cap;
        r[i] = r[i] > cap ? cap : r[i];
      }
      plane += row;
    }
    limited += plane;
  }
  halo_xy(g, nu);
  ghost_z(g, nu);
  return limited;
}

/* Position of the translated inflow field: integer and fractional cell shifts. */
typedef struct {
  int i, j;
  real fi, fj;
} shift_t;

static shift_t shift_at(const grid_t *g, const vl_config *c, double t) {
  double x = fmod(c->inflow_speed * t / c->dx, g->nx), y = fmod(c->inflow_drift * c->inflow_speed * t / c->dy, g->ny);
  shift_t s = {(int)x, (int)y, 0, 0};
  s.fi = (real)(x - s.i), s.fj = (real)(y - s.j);
  return s;
}

static inline real sample(const grid_t *g, const float *a, const shift_t *s, int i, int j, int k) {
  int i1 = i - s->i, j1 = j - s->j;
  i1 += i1 < 0 ? g->nx : 0;
  j1 += j1 < 0 ? g->ny : 0;
  int i0 = i1 ? i1 - 1 : g->nx - 1, j0 = j1 ? j1 - 1 : g->ny - 1;
  const float *p = a + (size_t)k * g->ny * g->nx, *r1 = p + (size_t)j1 * g->nx, *r0 = p + (size_t)j0 * g->nx;
  return (1 - s->fj) * ((1 - s->fi) * r1[i1] + s->fi * r1[i0]) + s->fj * ((1 - s->fi) * r0[i1] + s->fi * r0[i0]);
}

/* Restores the approach flow and removes heat in the fringe; optionally relaxes the plane mean everywhere. */
static double relax(const grid_t *g, const vl_config *c, real dt, real *u, real *v, real *w, real *s0, real *s1,
                    const real *ramp, double t) {
  const int nx = g->nx, ny = g->ny, f0 = c->fringe_start;
  const shift_t sh = shift_at(g, c, t);
  double removed = 0;
  for (int k = 0; k < g->nz; k++) {
    const real z = g->zc[k], target = c->u_target ? (real)c->u_target[k] : 0;
    if (f0 < nx) {
      double mu = 0, mv = 0, mb = 0;
      for (int j = 0; j < ny; j++) {
        ptrdiff_t o = at(g, 0, j, k);
        for (int i = f0; i < nx; i++) {
          mu += u[o + i];
          mv += v[o + i];
        }
        if (s1)
          for (int i = 0; i < f0 / 8; i++)
            mb += s1[o + i];
      }
      const double cnt = (double)ny * (nx - f0);
      const real du = target - (real)(mu / cnt), dv = -(real)(mv / cnt);
      const real base = s1 ? (real)(mb / ((double)ny * (f0 / 8))) : 0;
      for (int j = 0; j < ny; j++) {
        ptrdiff_t o = at(g, 0, j, k);
        for (int i = f0; i < nx; i++) {
          real r = 1 - expf(-dt * (real)c->fringe_rate * ramp[i - f0]), rs = 3 * r < 1 ? 3 * r : 1;
          if (c->inflow[0]) {
            u[o + i] += r * (sample(g, c->inflow[0], &sh, i, j, k) - u[o + i]);
            v[o + i] += r * (sample(g, c->inflow[1], &sh, i, j, k) - v[o + i]);
            w[o + i] += k ? r * (sample(g, c->inflow[2], &sh, i, j, k) - w[o + i]) : 0;
          } else {
            u[o + i] += r * du;
            v[o + i] += r * dv;
          }
          s0[o + i] *= 1 - rs;
          if (s1)
            s1[o + i] += rs * (base - s1[o + i]) * 0.3f;
        }
      }
    }
    if (c->nudge_rate > 0) {
      double mu = 0, mv = 0;
      for (int j = 0; j < ny; j++) {
        ptrdiff_t o = at(g, 0, j, k);
        for (int i = 0; i < nx; i++) {
          mu += u[o + i];
          mv += v[o + i];
        }
      }
      const real r = 1 - expf(-dt * (real)c->nudge_rate);
      const real du = r * (target - (real)(mu / ((double)nx * ny))), dv = -r * (real)(mv / ((double)nx * ny));
      for (int j = 0; j < ny; j++) {
        ptrdiff_t o = at(g, 0, j, k);
        for (int i = 0; i < nx; i++) {
          u[o + i] += du;
          v[o + i] += dv;
        }
      }
    }
    if (c->sponge_rate > 0 && z > c->sponge_base) {
      const real top = g->zc[g->nz - 1], x = (z - (real)c->sponge_base) / (top - (real)c->sponge_base);
      const real r = 1 - expf(-dt * (real)c->sponge_rate * x * x);
      for (int j = 0; j < ny; j++) {
        ptrdiff_t o = at(g, 0, j, k);
        double row = 0;
        for (int i = 0; i < c->budget_column; i++)
          row += s0[o + i];
        removed += r * row * g->dzc[k];
        for (int i = 0; i < nx; i++) {
          w[o + i] *= 1 - r;
          s0[o + i] *= 1 - r;
        }
      }
    }
  }
  return removed * g->dx * g->dy;
}

static void total_scalar(size_t n, const real *restrict a, const real *restrict b, real *restrict sum) {
  for (size_t q = 0; q < n; q++)
    sum[q] = a[q] + b[q];
}

static void add_sources(const vl_config *c, const int64_t *index, real h, real *s) {
  for (int64_t q = 0; q < c->n_source; q++)
    s[index[q]] += h * c->source_rate[q];
}

static double content(const grid_t *g, const real *s, int columns) {
  double total = 0;
  for (int k = 0; k < g->nz; k++) {
    double plane = 0;
    for (int j = 0; j < g->ny; j++) {
      const real *r = s + at(g, 0, j, k);
      for (int i = 0; i < columns; i++)
        plane += r[i];
    }
    total += plane * g->dzc[k];
  }
  return total * g->dx * g->dy;
}

static int64_t *translate(const grid_t *g, const int64_t *in, int64_t n) {
  int64_t *out = malloc((size_t)(n > 0 ? n : 1) * sizeof *out);
  for (int64_t q = 0; out && q < n; q++) {
    int64_t i = in[q] % g->nx, r = in[q] / g->nx;
    out[q] = at(g, (int)i, (int)(r % g->ny), (int)(r / g->ny));
  }
  return out;
}

static void accumulate(const grid_t *g, const real *a, double weight, double *mean) {
  if (!mean)
    return;
  for (int k = 0; k < g->nz; k++)
    for (int j = 0; j < g->ny; j++) {
      const real *r = a + at(g, 0, j, k);
      double *restrict m = mean + ((size_t)k * g->ny + j) * g->nx;
      for (int i = 0; i < g->nx; i++)
        m[i] += weight * r[i];
    }
}

static void profiles(const grid_t *g, const real *u, const real *v, const real *w, const real *nu, double weight,
                     double *out) {
  const double cells = (double)g->nx * g->ny;
  for (int k = 0; k < g->nz; k++) {
    double s[6] = {0};
    for (int j = 0; j < g->ny; j++) {
      ptrdiff_t o = at(g, 0, j, k);
      for (int i = 0; i < g->nx; i++) {
        ptrdiff_t m = o + i;
        double a = u[m], b = v[m], c = w[m];
        s[0] += a;
        s[1] += a * a;
        s[2] += b * b;
        s[3] += c * c;
        if (k) {
          s[4] += .25 * (w[m] + w[m - 1]) * (u[m] + u[m - g->sxy]);
          s[5] -= .25 * (nu[m] + nu[m - 1] + nu[m - g->sxy] + nu[m - g->sxy - 1]) *
                  ((u[m] - u[m - g->sxy]) * g->rdzw[k] + (w[m] - w[m - 1]) * g->rdx);
        }
      }
    }
    for (int a = 0; a < 6; a++)
      out[6 * k + a] += weight * s[a] / cells;
  }
}

/* Vanishing scalar values far from the plume would otherwise run in slow subnormal arithmetic. */
static void flush_subnormals(void) {
#if defined(__SSE__)
  _mm_setcsr(_mm_getcsr() | 0x8040);
#elif defined(__aarch64__)
  uint64_t control;
  __asm__ volatile("mrs %0, fpcr" : "=r"(control));
  __asm__ volatile("msr fpcr, %0" : : "r"(control | (1ull << 24)));
#endif
}

int vl_run(const vl_config *c, vl_result *r) {
  const double started = now();
  flush_subnormals();
  grid_t g = {.nx = c->nx, .ny = c->ny, .nz = c->nz, .dx = (real)c->dx, .dy = (real)c->dy};
  g.sx = (c->nx + 2 * GHOST + 15) / 16 * 16;
  g.sxy = g.sx * (c->ny + 2 * GHOST);
  g.n = (size_t)g.sxy * (c->nz + 2);
  g.rdx = 1 / g.dx;
  g.rdy = 1 / g.dy;
  real *metric = calloc(4 * (size_t)c->nz + 4, sizeof(real));
  if (!metric)
    return r->status = 3;
  g.zc = metric, g.dzc = metric + c->nz, g.rdzc = metric + 2 * c->nz, g.rdzw = metric + 3 * c->nz;
  for (int k = 0; k < c->nz; k++) {
    g.dzc[k] = (real)(c->z_face[k + 1] - c->z_face[k]);
    g.zc[k] = (real)(.5 * (c->z_face[k + 1] + c->z_face[k]));
    g.rdzc[k] = 1 / g.dzc[k];
    if (k)
      g.rdzw[k] = 1 / (g.zc[k] - g.zc[k - 1]);
  }
  enum { U, V, W, S, B, U0, V0, W0, S0, B0, U1, V1, W1, S1, B1, P, D, NU, BU, COUNT };
  const int two = c->n_scalars == 2;
  real *f[COUNT] = {0};
  int failed = 0;
  for (int a = 0; a < COUNT; a++) {
    if (!two && (a == B || a == B0 || a == B1 || a == BU))
      continue;
    f[a] = volume(&g);
    failed |= !f[a];
  }
  poisson_t ps = {0};
  mask_t mask = {0};
  workspace_t ws = {{0}};
  int64_t *src = translate(&g, c->source_index, c->n_source), *prb = translate(&g, c->probe_index, c->n_probe);
  const int nf = c->nx > c->fringe_start ? c->nx - c->fringe_start : 1;
  real *ramp = malloc((size_t)nf * sizeof(real));
  double *group = calloc((size_t)c->n_group + 1, sizeof(double)), *weight = calloc((size_t)c->n_group + 1, sizeof(double));
  failed |= !src || !prb || !ramp || !group || !weight || poisson_init(&ps, &g) || mask_init(&mask, &g, c) ||
            workspace_init(&ws, &g);
  r->status = failed ? 3 : 0;
  r->steps = r->series_count = 0;
  if (failed)
    goto done;
  for (int i = 0; i < nf; i++) {
    double x = sin(M_PI * (i + .5) / nf);
    ramp[i] = (real)(x * x);
  }
  for (int64_t q = 0; q < c->n_probe; q++)
    if (c->probe_group && c->probe_group[q] >= 0)
      weight[c->probe_group[q]] += 1;
  load(&g, r->u, f[U]);
  load(&g, r->v, f[V]);
  load(&g, r->w, f[W]);
  load(&g, r->s0, f[S]);
  if (two)
    load(&g, r->s1, f[B]);
  for (int pass = 0; pass < 3; pass++) {
    project(&g, &ps, &mask, 1.f, f[U], f[V], f[W], f[P], f[D]);
  }
  memset(f[P], 0, g.n * sizeof(real));

  const double t_end = c->t_spin + c->t_average;
  double t = 0, next = 0, content0 = 0, flux = 0, averaged = 0, sponge = 0, samples = 0, limited = 0;
  int averaging = 0;
  while (t < t_end) {
    halo_xy(&g, f[S]);
    ghost_z(&g, f[S]);
    if (two) {
      halo_xy(&g, f[B]);
      ghost_z(&g, f[B]);
      total_scalar(g.n, f[S], f[B], f[BU]);
    }
    eddy_viscosity(&g, c, f[U], f[V], f[W], two ? f[BU] : f[S], f[NU]);
    double rate = courant_rate(&g, f[U], f[V], f[W]);
    if (!(rate < 1e5)) {
      r->status = 1;
      break;
    }
    if (c->wall_limit > 0 && now() - started > c->wall_limit) {
      r->status = 2;
      break;
    }
    double dt = c->courant / (rate + 1e-9);
    dt = dt < c->dt_max ? dt : c->dt_max;
    dt = dt < t_end - t ? dt : t_end - t + 1e-9;
    if (c->closure != 2)
      limited += (double)limit_viscosity(&g, c, dt, f[NU]);
#define SWAP(a, b)                                                                                                     \
  do {                                                                                                                 \
    real *tmp = f[a];                                                                                                  \
    f[a] = f[b];                                                                                                       \
    f[b] = tmp;                                                                                                        \
  } while (0)
    const double frac[3] = {1. / 3., .5, 1.};
    for (int a = 0; a < 3; a++) {
      const real h = (real)(dt * frac[a]);
      const int iu = a ? U1 : U, iv = a ? V1 : V, iw = a ? W1 : W, is = a ? S1 : S, ib = a ? B1 : B;
      const real *b = f[is];
      if (two) {
        if (a)
          total_scalar(g.n, f[is], f[ib], f[BU]);
        b = f[BU];
      }
      advance_momentum(&g, c, &ws, h, f[iu], f[iv], f[iw], b, f[P], f[NU], f[U], f[V], f[W], f[U0], f[V0], f[W0]);
      advance_scalar(&g, c, &ws, &mask, h, 0, f[iu], f[iv], f[iw], f[is], f[NU], f[S], f[S0]);
      add_sources(c, src, h, f[S0]);
      if (two)
        advance_scalar(&g, c, &ws, &mask, h, 1, f[iu], f[iv], f[iw], f[ib], f[NU], f[B], f[B0]);
      if (a == 2 || r->steps == 0) /* the first step has no earlier pressure */
        project(&g, &ps, &mask, h, f[U0], f[V0], f[W0], f[P], f[D]);
      else
        predict_stage(&g, &mask, f[U0], f[V0], f[W0]);
      SWAP(U0, U1);
      SWAP(V0, V1);
      SWAP(W0, W1);
      SWAP(S0, S1);
      halo_xy(&g, f[S1]);
      ghost_z(&g, f[S1]);
      if (two) {
        SWAP(B0, B1);
        halo_xy(&g, f[B1]);
        ghost_z(&g, f[B1]);
      }
    }
    SWAP(U, U1);
    SWAP(V, V1);
    SWAP(W, W1);
    SWAP(S, S1);
    if (two)
      SWAP(B, B1);
    const double removed = relax(&g, c, (real)dt, f[U], f[V], f[W], f[S], two ? f[B] : NULL, ramp, t);
    halo_xy(&g, f[U]);
    halo_xy(&g, f[V]);
    halo_xy(&g, f[W]);
    ghost_z(&g, f[U]);
    ghost_z(&g, f[V]);
    ghost_w(&g, f[W]);
    t += dt;
    r->steps++;
    if (t >= c->t_spin) {
      if (!averaging) {
        averaging = 1;
        content0 = content(&g, f[S], c->budget_column);
      } else {
        averaged += dt;
        sponge += removed;
        for (int64_t q = 0; q < c->n_probe; q++)
          r->probe_mean[q] += dt * f[S][prb[q]];
        if (r->steps % 4 == 0) {
          accumulate(&g, f[S], 1, r->mean_s0);
          accumulate(&g, f[U], 1, r->mean_u);
          accumulate(&g, f[W], 1, r->mean_w);
          if (two)
            accumulate(&g, f[B], 1, r->mean_s1);
          if (r->profile)
            profiles(&g, f[U], f[V], f[W], f[NU], 1, r->profile);
          samples += 1;
        }
        halo_xy(&g, f[S]);
        double sum = 0;
        for (int k = 0; k < g.nz; k++) {
          double plane = 0;
          for (int j = 0; j < g.ny; j++) {
            ptrdiff_t m = at(&g, c->budget_column, j, k);
            plane += .5 * f[U][m] * (f[S][m] + f[S][m - 1]);
          }
          sum += plane * g.dzc[k];
        }
        flux += dt * sum * g.dy;
      }
    }
    if (c->n_group > 0 && t >= next && r->series_count < r->series_capacity) {
      memset(group, 0, (size_t)c->n_group * sizeof(double));
      for (int64_t q = 0; q < c->n_probe; q++)
        if (c->probe_group[q] >= 0)
          group[c->probe_group[q]] += f[S][prb[q]];
      for (int q = 0; q < c->n_group; q++)
        r->series[r->series_count * c->n_group + q] = group[q] / weight[q];
      r->series_count++;
      next += c->t_series;
    }
  }
  samples = samples > 0 ? samples : 1;
  double *means[4] = {r->mean_s0, r->mean_u, r->mean_w, two ? r->mean_s1 : NULL};
  const size_t cells = (size_t)g.nx * g.ny * g.nz;
  for (int a = 0; a < 4; a++)
    for (size_t q = 0; means[a] && q < cells; q++)
      means[a][q] /= samples;
  for (int q = 0; r->profile && q < 6 * g.nz; q++)
    r->profile[q] /= samples;
  for (int64_t q = 0; averaged > 0 && q < c->n_probe; q++)
    r->probe_mean[q] /= averaged;
  r->heat_flux = averaged > 0 ? flux / averaged : 0;
  r->storage_rate = averaged > 0 ? (content(&g, f[S], c->budget_column) - content0) / averaged : 0;
  r->sponge_heat = averaged > 0 ? sponge / averaged : 0;
  r->averaged_time = averaged;
  r->limited_fraction = r->steps ? limited / ((double)r->steps * g.nx * g.ny * g.nz) : 0;
  r->dt_mean = r->steps ? t / (double)r->steps : 0;
  double leak = 0, div = 0;
  for (int64_t q = 0; q < mask.nu; q++)
    leak += pow(f[U][mask.iu[q]], 2);
  for (int64_t q = 0; q < mask.nv; q++)
    leak += pow(f[V][mask.iv[q]], 2);
  for (int64_t q = 0; q < mask.nw; q++)
    leak += pow(f[W][mask.iw[q]] - mask.vw[q], 2);
  const int64_t faces = mask.nu + mask.nv + mask.nw;
  leak = faces ? sqrt(leak / (double)faces) : 0;
  const int last = c->fringe_start < g.nx ? c->fringe_start - 1 : g.nx;
  for (int k = 0; k < g.nz; k++)
    for (int j = 0; j < g.ny; j++)
      for (int i = 0; i < last; i++) {
        ptrdiff_t m = at(&g, i, j, k);
        div = fmax(div, fabs((f[U][m + 1] - f[U][m]) * g.rdx + (f[V][m + g.sx] - f[V][m]) * g.rdy +
                             (f[W][m + g.sxy] - f[W][m]) * g.rdzc[k]));
      }
  r->solid_leak = leak;
  r->max_divergence = div;
  store(&g, f[U], r->u);
  store(&g, f[V], r->v);
  store(&g, f[W], r->w);
  store(&g, f[S], r->s0);
  if (two)
    store(&g, f[B], r->s1);
done:
  for (int a = 0; a < COUNT; a++)
    free(f[a]);
  free(metric);
  free(src);
  free(prb);
  free(ramp);
  free(group);
  free(weight);
  poisson_free(&ps);
  mask_free(&mask);
  workspace_free(&ws);
  r->wall_seconds = now() - started;
  return r->status;
}
