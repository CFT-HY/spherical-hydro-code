/** @file alloc.c 
 *
 * Allocate, free, zero fields; handle neighbour lookup
 */
#include "hydro.h"

/** Allocate memory for all fields in `hydro_fields`.
 */
void alloc_fields(hydro_fields *f, hydro_params p) {
  // location labels set up in initial condition functions
  f->xe = (double *) malloc(p.L*sizeof(double));
  f->xc = (double *) malloc(p.L*sizeof(double));

  // fields below also set up in initial condition functions
  f->phi = (double *) malloc(p.L*sizeof(double));
  f->pi_future = (double *) malloc(p.L*sizeof(double));
  f->T = (double *) malloc(p.L*sizeof(double));
  f->E = (double *) malloc(p.L*sizeof(double));
  f->Z = (double *) malloc(p.L*sizeof(double));
  f->v = (double *) malloc(p.L*sizeof(double));
  f->W = (double *) malloc(p.L*sizeof(double));
  
  // pi gets initialised in backstep
  f->pi = (double *) malloc(p.L*sizeof(double));

  // phiold initialised by evolve_field
  f->phiold = (double *) malloc(p.L*sizeof(double));

  // equation of state (obtained by eq_of_state first time
  // and used in hydro)
  f->kappa = (double *) malloc(p.L*sizeof(double));

  // pressure (obtained by eq_of_state first time
  // and used in hydro)
  f->p = (double *) malloc(p.L*sizeof(double));

  // (calloc considered harmful)
}

/** Set all sites in all fields in `hydro_fields` to zero. 
 */
void zero_fields(hydro_fields f, hydro_params p) {

  int x;

  // We don't need to do this because create_gaussian_bubble
  // initialises everything, but it keeps valgrind quiet.
  for(x=0;x<p.L;x++) {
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

/** Set up lookup table for nearest neighbour in positive and 
 * negative directions.
 */
int **init_nb(hydro_params p) {
  int x;

  int **nb;

  // set up nb lookup table
  nb = (int **) malloc(p.L*sizeof(int *));
  
  for(x=0; x<p.L; x++) {
    
    nb[x] = (int *)malloc(2*sizeof(int));

    // R.h.s. neighbour
    nb[x][0] = x+1;
    // L.l.s. neighbour
    nb[x][1] = x-1;
    
    // Reflective boundary conditions:
    // Left boundary
    if(nb[x][1] == -1)
      nb[x][1] = 0;

    // Right boundary
    if(nb[x][0] == p.L)
      nb[x][0] = p.L-1;
    
    // These would be the periodic bc's...
    // nb[x][0] = (x+1)%N;
    // nb[x][1] = (x+N-1)%N;
    // ... which make no sense on a sphere
  }

  return nb;
}

/** Free nearest neighbour lookup table.
 */
void free_nb(int **nb, hydro_params p) {
  int x;

  for(x=0; x<p.L; x++) {
    free(nb[x]);
  }
  
  free(nb);
}

