/* Shared definitions for the ventles large-eddy kernel. */
#ifndef VENTLES_KERNEL_H
#define VENTLES_KERNEL_H

#include <complex.h>
#include <fftw3.h>
#include <stddef.h>
#include <stdint.h>

#define GHOST 2
#define MAX_SCALARS 2

typedef float real;

/* Inputs. Index order of every volume passed by the caller is (k, j, i). */
typedef struct {
  int32_t nx, ny, nz;
  double dx, dy;
  const double *z_face;        /* nz + 1 heights, m */
  double z0;                   /* roughness length, m; 0 selects a free-slip surface */
  double gbeta;                /* buoyancy parameter, m s-2 K-1; 0 switches buoyancy off */
  const double *u_target;      /* mean wind profile restored in the fringe, m s-1 */
  double force_x;              /* uniform streamwise acceleration, m s-2 */
  int32_t fringe_start;        /* first column of the fringe zone; nx disables it */
  double fringe_rate;          /* peak relaxation rate for momentum, s-1 */
  const float *inflow[3];      /* turbulent velocity restored in the fringe, translated horizontally; or NULL */
  double inflow_speed;         /* translation speed of the inflow field along x, m s-1 */
  double inflow_drift;         /* translation along y as a fraction of the speed along x */
  double nudge_rate;           /* relaxation of the plane-mean wind to u_target everywhere, s-1 */
  double smagorinsky;          /* coefficient C_s (closure 0) or Poincare constant (closure 1) */
  int32_t closure;             /* 0 Smagorinsky with Richardson correction, 1 minimum dissipation,
                                  2 constant viscosity equal to the coefficient, m2 s-1,
                                  3 Smagorinsky without the Richardson correction */
  int32_t limiter;             /* 0 Koren, 1 central scheme limited by twice the upstream gradient ratio */
  double prandtl_t;            /* turbulent Prandtl number */
  double courant;              /* sum of directional Courant numbers */
  double dt_max;               /* s */
  int32_t n_scalars;           /* 1, or 2 when a background temperature is carried */
  double surface_flux;         /* kinematic surface heat flux into scalar 1, K m s-1 */
  const double *strat;         /* background gradient of scalar 1 on z faces, K m-1, or NULL */
  double sponge_base;          /* height above which vertical motion is damped, m */
  double sponge_rate;          /* s-1 */
  const uint8_t *cell_type;    /* 0 air, 1 solid, 2 unit casing */
  const float *w_unit;         /* prescribed vertical velocity in casing cells, m s-1 */
  int64_t n_source;            /* heated cells */
  const int64_t *source_index; /* flat (k, j, i) index */
  const float *source_rate;    /* K s-1 applied to scalar 0 */
  int64_t n_probe;             /* cells averaged individually in time */
  const int64_t *probe_index;
  int32_t n_group;             /* probe groups with recorded time series */
  const int32_t *probe_group;  /* group of each probe, or -1 */
  double t_spin, t_average, t_series;
  int32_t budget_column;       /* column where the streamwise heat flux is measured */
  double wall_limit;           /* wall-clock limit, s; 0 disables it */
} vl_config;

/* Outputs, allocated by the caller. */
typedef struct {
  float *u, *v, *w, *s0, *s1;  /* final fields; on entry, initial fields */
  double *probe_mean;          /* n_probe */
  double *series;              /* series_capacity * n_group */
  int64_t series_capacity;
  int64_t series_count;
  double *mean_s0, *mean_u, *mean_w, *mean_s1; /* nz * ny * nx, or NULL */
  double *profile;             /* nz * 6: u, uu, vv, ww, uw resolved, uw subgrid */
  double heat_flux;            /* time-mean streamwise flux of scalar 0, K m3 s-1 */
  double storage_rate;         /* mean change of scalar 0 content, K m3 s-1, fringe excluded */
  double sponge_heat;          /* scalar 0 removed by the sponge upstream of the budget column, K m3 s-1 */
  double averaged_time, dt_mean, max_divergence, wall_seconds;
  double solid_leak;           /* root-mean-square error of the prescribed velocity on closed and fan faces, m s-1 */
  double limited_fraction;     /* cells whose eddy viscosity was limited for stability, mean over steps */
  int64_t steps;
  int32_t status;              /* 0 complete, 1 diverged, 2 wall limit, 3 memory */
} vl_result;

typedef struct {
  int nx, ny, nz;
  ptrdiff_t sx, sxy;
  size_t n;
  real dx, dy, rdx, rdy;
  real *zc, *dzc, *rdzc, *rdzw; /* rdzw[k]: inverse distance between centres k-1 and k */
} grid_t;

typedef struct {
  fftwf_plan forward, backward;
  float *buffer;
  fftwf_complex *hat;
  float *cp, *den;
  size_t modes;
} poisson_t;

typedef struct {
  int top;               /* planes k < top contain masked faces */
  real *mx, *my, *mz;    /* 0 on closed faces, 1 otherwise; planes 0..top */
  real *mzd;             /* 0 on faces without diffusion */
  int64_t nu, nv, nw;
  int64_t *iu, *iv, *iw;
  real *vw;
} mask_t;

static inline ptrdiff_t at(const grid_t *g, int i, int j, int k) {
  return (ptrdiff_t)(k + 1) * g->sxy + (ptrdiff_t)(j + GHOST) * g->sx + (i + GHOST);
}

void halo_xy(const grid_t *g, real *a);
void ghost_z(const grid_t *g, real *a);
void ghost_w(const grid_t *g, real *w);

int poisson_init(poisson_t *p, const grid_t *g);
void poisson_free(poisson_t *p);
void poisson_solve(poisson_t *p, const grid_t *g);

void eddy_viscosity(const grid_t *g, const vl_config *c, const real *u, const real *v, const real *w,
                    const real *b, real *nu);

typedef struct {
  real *plane[24];
} workspace_t;
int workspace_init(workspace_t *ws, const grid_t *g);
void workspace_free(workspace_t *ws);

void advance_momentum(const grid_t *g, const vl_config *c, workspace_t *ws, real h, const real *u,
                      const real *v, const real *w, const real *b, const real *p, const real *nu,
                      const real *u0, const real *v0, const real *w0, real *un, real *vn, real *wn);
void advance_scalar(const grid_t *g, const vl_config *c, workspace_t *ws, const mask_t *m, real h,
                    int background, const real *u, const real *v, const real *w, const real *s,
                    const real *nu, const real *s0, real *sn);

int vl_run(const vl_config *c, vl_result *r);

#endif
