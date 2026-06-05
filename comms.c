/** @file comms.c
 *
 * Communications between nodes (if this were a parallel code)
 * and handling of boundary conditions.
 *
 * Note that in spherical geometry the nature of the
 * system requires that some boundary conditions are implemented
 * in the main code, e.g. in evolve_hydro(). Would be good to clean
 * that up at some point.
 */
#include "hydro.h"

void halo_field(double *field, hydro_params p) {
  // apply boundary conditions
#ifndef PERIODIC_BC
  field[0] = field[1];
  field[p.L + 1] = field[p.L];
#else
#if DIM==1
  field[0] = field[p.L];
  field[p.L + 1] = field[1];
#else
#error PERIODIC_BC allowed only for DIM=1
#endif
#endif
}


void halo_all_fields(hydro_fields f, hydro_params p) {
  halo_field(f.xe, p);
  halo_field(f.xc, p);
  halo_field(f.phi, p);
  halo_field(f.pi_future, p);
  halo_field(f.T, p);
  halo_field(f.E, p);
  halo_field(f.Z, p);
  halo_field(f.v, p);
  halo_field(f.W, p);

  halo_field(f.pi, p);
  halo_field(f.phiold, p);
  halo_field(f.kappa, p);
  halo_field(f.p, p);
}
