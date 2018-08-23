/*
 * alloc.c 
 *
 * Allocate, free, zero fields; handle neighbour lookup
 */
#include "hydro.h"

void alloc_fields(hydro_fields *f, hydro_params p) {
  // location labels set up in initial condition functions
  f->xe = (double *) malloc(p.N*sizeof(double));
  f->xc = (double *) malloc(p.N*sizeof(double));

  // fields below also set up in initial condition functions
  f->phi = (double *) malloc(p.N*sizeof(double));
  f->pifull = (double *) malloc(p.N*sizeof(double));
  f->T = (double *) malloc(p.N*sizeof(double));
  f->U = (double *) malloc(p.N*sizeof(double));
  f->E = (double *) malloc(p.N*sizeof(double));
  f->Z = (double *) malloc(p.N*sizeof(double));
  f->v = (double *) malloc(p.N*sizeof(double));
  f->gb = (double *) malloc(p.N*sizeof(double));
  
  // pi gets initialised in backstep
  f->pi = (double *) malloc(p.N*sizeof(double));

  // phiold initialised by evolve_field
  f->phiold = (double *) malloc(p.N*sizeof(double));

  // equation of state (obtained by eq_of_state first time
  // and used in hydro)
  f->kappa = (double *) malloc(p.N*sizeof(double));

  // pressure (obtained by eq_of_state first time
  // and used in hydro)
  f->p = (double *) malloc(p.N*sizeof(double));

  // (calloc considered harmful)
}


void zero_fields(hydro_fields f, hydro_params p) {

  int x;

  // We don't need to do this because create_gaussian_bubble
  // initialises everything, but it keeps valgrind quiet.
  for(x=0;x<p.N;x++) {
    f.xe[x] = 0.0000;
    f.xc[x] = 0.0000;

    f.phi[x] = 0.0000;
    f.pifull[x] = 0.0000;
    f.T[x] = 0.0000;
    f.U[x] = 0.0000;
    f.E[x] = 0.0000;
    f.Z[x] = 0.0000;
    f.v[x] = 0.0000;
    f.gb[x] = 0.0000;

    f.pi[x] = 0.0000;
    f.phiold[x] = 0.0000;
    f.kappa[x] = 0.0000;
    f.p[x] = 0.0000;
  }

}

void free_fields(hydro_fields *f) {
  free(f->xe);
  free(f->xc);
  free(f->phi);
  free(f->pifull);
  free(f->phiold);
  free(f->U);
  free(f->T);
  free(f->E);
  free(f->Z);
  free(f->v);
  free(f->gb);
  free(f->kappa);
  free(f->p);
  free(f->pi);
}

int **init_nb(hydro_params p) {
  int x;

  int **nb;

  // set up nb lookup table
  nb = (int **) malloc(p.N*sizeof(int *));
  
  for(x=0; x<p.N; x++) {
    
    nb[x] = (int *)malloc(2*sizeof(int));

    nb[x][0] = x+1;
    nb[x][1] = x-1;
    
    // Reflective
    if(nb[x][1] == -1)
      nb[x][1] = 0;
    
    if(nb[x][0] == p.N)
      nb[x][0] = p.N-1;
    
    // These would be the periodic bc's...
    // nb[x][0] = (x+1)%N;
    // nb[x][1] = (x+N-1)%N;
    // ... which make no sense on a sphere
  }

  return nb;
}

void free_nb(int **nb, hydro_params p) {
  int x;

  for(x=0; x<p.N; x++) {
    free(nb[x]);
  }
  
  free(nb);
}

