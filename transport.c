/** @file transport.c
 *
 * This file contains the functions that perform advection.
 *
 * We have two versions, depending on whether the field being advected
 * lives on lattice sites or between them.
 *
 * Currently we use simple donor cell advection. We may need to look
 * into fancier advection methods to avoid getting strong shocks.
 */
#include "hydro.h"

/** Donor cell advection for `f.E`.
 *
 *
 * Simple donor cell i.e the value of `f.E` at the boundary is taken
 * to be the same as the value in the body of the cell. It may be more
 * consistent to swap to piecewise-linear advection.
 */
void donor_E(hydro_fields f, hydro_params p) {

  double s = p.dt / p.dx;

  int x;

  // Flux field
  double *F = (double *)malloc((p.L + 2) * sizeof(double));
  // (Slow: see comments about this in eos.c)

  // Calculate flux
  // see advection chapter (4) PDF included
  for (x = 1; x <= p.info_max; x++) {
    if (f.v[x] >= 0.0)
      F[x] = f.v[x] * SURF_FAC(f.xe[x]) * f.E[x];
    else
      F[x] = f.v[x] * SURF_FAC(f.xe[x]) * f.E[x + 1];
  }

  // BC's wrap
#ifndef PERIODIC_BC
  F[1] = 0.0;
#endif

  halo_field(F, p);

  for (x = 1; x <= p.info_max; x++)
    f.E[x] = f.E[x] - s * (F[x] - F[x - 1]) / (SURF_FAC(f.xc[x]));

  // E[0] does not get updated (zone centred, formally at r=0)
  //  - implement dE/dr = 0 at origin. MBH 25.11.18
#ifndef PERIODIC_BC
  f.E[1] = f.E[2];
#endif

  halo_field(f.E, p);

  free(F);
}

/** Donor cell advection for `f.Z`.
 *
 *
 * Simple donor cell i.e the value of `f.Z` at the boundary is taken
 * to be the same as the value in the body of the cell. It may be more
 * consistent to swap to piecewise-linear advection.
 *
 *
 */
void donor_Z(hydro_fields f, hydro_params p) {

  double s = p.dt / p.dx;

  double vc;
  int x;

  double *F = (double *)malloc((p.L + 2) * sizeof(double));

  for (x = 1; x <= p.info_max; x++) {
    vc = 0.5 * (f.v[x - 1] + f.v[x]);

    if (vc >= 0.0)
      F[x] = vc * SURF_FAC(f.xc[x]) * f.Z[x - 1];
    else
      F[x] = vc * SURF_FAC(f.xc[x]) * f.Z[x];
  }

  // ??? should have F[1] = 0 here
  halo_field(F, p);

  for (x = 1; x <= p.info_max; x++)
    f.Z[x] = f.Z[x] - s * (F[x + 1] - F[x]) / (f.xe[x] * f.xe[x]);

  // BC's wrap
#ifndef PERIODIC_BC
  f.Z[1] = 0.0;
#endif

  halo_field(f.E, p);

  free(F);
}

/** Advection for `f.E` using Van Leer.
 *
 */
void van_leer_E(hydro_fields f, hydro_params p) {

  int x;

  double *F = (double *)malloc((p.L + 2) * sizeof(double));
  double *delta = (double *)malloc((p.L + 2) * sizeof(double));

  double s = p.dt / p.dx;

  double r;

  for (x = 1; x <= p.info_max; x++) {
    r = (f.E[x] - f.E[x - 1]) * (f.E[x + 1] - f.E[x]);

    if (r > 0)
      delta[x] = 2 * r / (f.E[x + 1] - f.E[x - 1]);
    else
      delta[x] = 0.0;
  }

#ifndef PERIODIC_BC
  delta[1] = 0.0;
#endif

  halo_field(delta, p);

  for (x = 1; x <= p.info_max; x++) {
    if (f.v[x] > 0)
      F[x] = f.v[x] * SURF_FAC(f.xe[x]) *
             (f.E[x] + 0.5 * (1.0 - f.v[x] * s) * delta[x]);
    else
      F[x] = f.v[x] * SURF_FAC(f.xe[x]) *
             (f.E[x + 1] - 0.5 * (1.0 + f.v[x] * s) * delta[x + 1]);
  }

#ifndef PERIODIC_BC
  F[1] = 0.0;
#endif

  halo_field(F, p);

  // "Advect D"
  for (x = 1; x <= p.info_max; x++)
    f.E[x] = f.E[x] - s * (F[x] - F[x - 1]) / (SURF_FAC(f.xc[x]));

  // E[0] does not get updated (zone centred, formally at r=0)
  //  - implement dE/dr = 0 at origin. MBH 25.11.18
#ifndef PERIODIC_BC
  f.E[0] = f.E[1];
#endif

  free(delta);
  free(F);
}

/** Advection for `f.Z` using Van Leer.
 *
 */
void van_leer_Z(hydro_fields f, hydro_params p) {

  int x;

  double *F = (double *)malloc((p.L + 2) * sizeof(double));
  double *delta = (double *)malloc((p.L + 2) * sizeof(double));

  double s = p.dt / p.dx;

  double r;
  double vc;

  for (x = 1; x <= p.info_max; x++) {
    r = (f.Z[x] - f.Z[x - 1]) * (f.Z[x + 1] - f.Z[x]);

    if (r > 0)
      delta[x] = 2 * r / (f.Z[x + 1] - f.Z[x - 1]);
    else
      delta[x] = 0.0;
  }

  // Probably not
  //  delta[0] = 0.0;

  halo_field(delta, p);

  for (x = 1; x <= p.info_max; x++) {
    vc = 0.5 * (f.v[x - 1] + f.v[x]);

    if (vc > 0)
      F[x] = vc * SURF_FAC(f.xc[x]) *
             (f.Z[x - 1] + 0.5 * (1.0 - vc * s) * delta[x - 1]);
    else
      F[x] = vc * SURF_FAC(f.xc[x]) *
             (f.Z[x + 1] - 0.5 * (1.0 + vc * s) * delta[x]);
  }

#ifndef PERIODIC_BC
  F[1] = 0.0;
#endif

  halo_field(F, p);

  // "Advect Z"
  for (x = 1; x <= p.info_max; x++)
    f.Z[x] = f.Z[x] - s * (F[x + 1] - F[x]) / (SURF_FAC(f.xe[x]));

  halo_field(f.Z, p);

  free(delta);
  free(F);
}
