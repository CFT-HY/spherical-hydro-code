/** @file alloc.c
 *
 * Allocate, free, zero fields; handle neighbour lookup
 */
#include "hydro.h"

/** Allocate memory for all fields in `hydro_fields`.
 */
void alloc_fields(hydro_fields *f, hydro_params p) {
  // location labels set up in initial condition functions
  f->xe = (double *)malloc((p.L + 2) * sizeof(double));
  f->xc = (double *)malloc((p.L + 2) * sizeof(double));

  // fields below also set up in initial condition functions
  f->phi = (double *)malloc((p.L + 2) * sizeof(double));
  f->pi_future = (double *)malloc((p.L + 2) * sizeof(double));
  f->T = (double *)malloc((p.L + 2) * sizeof(double));
  f->E = (double *)malloc((p.L + 2) * sizeof(double));
  f->Z = (double *)malloc((p.L + 2) * sizeof(double));
  f->v = (double *)malloc((p.L + 2) * sizeof(double));
  f->W = (double *)malloc((p.L + 2) * sizeof(double));

  // pi gets initialised in backstep
  f->pi = (double *)malloc((p.L + 2) * sizeof(double));

  // phiold initialised by evolve_field
  f->phiold = (double *)malloc((p.L + 2) * sizeof(double));

  // equation of state (obtained by eq_of_state first time
  // and used in hydro)
  f->kappa = (double *)malloc((p.L + 2) * sizeof(double));

  // pressure (obtained by eq_of_state first time
  // and used in hydro)
  f->p = (double *)malloc((p.L + 2) * sizeof(double));

  // (calloc considered harmful)
}

/** Set all sites in all fields in `hydro_fields` to zero.
 */
void zero_fields(hydro_fields f, hydro_params p) {

  int x;

  // We don't need to do this because create_gaussian_bubble
  // initialises everything, but it keeps valgrind quiet.
  for (x = 0; x <= p.L + 1; x++) {
    f.xe[x] = 0.0000;
    f.xc[x] = 0.0000;

    f.phi[x] = 0.0000;
    f.pi_future[x] = 0.0000;
    f.T[x] = 0.0000;
    f.E[x] = 0.0000;
    f.Z[x] = 0.0000;
    f.v[x] = 0.0000;
    f.W[x] = 0.0000;

    f.pi[x] = 0.0000;
    f.phiold[x] = 0.0000;
    f.kappa[x] = 0.0000;
    f.p[x] = 0.0000;
  }
}

/** Free memory for all fields in `hydro_fields`.
 */
void free_fields(hydro_fields *f) {
  free(f->xe);
  free(f->xc);
  free(f->phi);
  free(f->pi_future);
  free(f->phiold);
  free(f->T);
  free(f->E);
  free(f->Z);
  free(f->v);
  free(f->W);
  free(f->kappa);
  free(f->p);
  free(f->pi);
}
