/** @file output.c
 *
 * Things that we could in principle calculate offline, but
 * that are nice to know.
 */
#include "hydro.h"

/** Estimated position of wall.
 * Straight from fortran _BUT_ no interpolation of position.
 */
double wallpos(hydro_fields f, hydro_params p) {

  int x, xmax;

  double Vmax, Vtest;

  Vmax = Vf(p, f.T[1], f.phi[1]);
  xmax = 0;

  // Just search for maxmimum
  for (x = 2; x <= p.L; x++) {
    Vtest = Vf(p, f.T[x], f.phi[x]);
    if (Vtest > Vmax) {
      xmax = x;
      Vmax = Vtest;
    }
  }

  return f.xc[xmax];
}

/** Returns the maximum boost factor of the fluid in the simulation on the
 * current timestep.
 */
double get_gamma_max(hydro_fields f, hydro_params p) {

  int x;

  double Wmax = f.W[1];
  double Wtest;

  for (x = 2; x <= p.L; x++) {
    Wtest = f.W[x];
    if (Wtest > Wmax) {
      Wmax = Wtest;
    }
  }

  return Wmax;
}

/** Returns the minimum value of the temperature in the simulation on the
 * current timestep.
 */
double get_T_min(hydro_fields f, hydro_params p) {

  int x;

  double Tmin = f.T[1];
  double Ttest;

  for (x = 2; x <= p.L; x++) {
    Ttest = f.T[x];
    if (Ttest < Tmin) {
      Tmin = Ttest;
    }
  }

  return Tmin;
}

/** Find how big the damping term is getting!
 * This should be much less than 1.
 */
double get_s_max(hydro_fields f, hydro_params p) {

  int x;

#ifdef DIMENSIONLESS
  double smax = 0.5 * p.dt * (p.C * f.phi[1] * f.phi[1] / f.T[1]) * f.W[1];
#else
  double smax = 0.5 * p.dt * p.C * f.W[1];
#endif
  double stest;

  for (x = 2; x <= p.L; x++) {
#ifdef DIMENSIONLESS
    stest = 0.5 * p.dt * (p.C * f.phi[x] * f.phi[x] / f.T[x]) * f.W[x];
#else
    stest = 0.5 * p.dt * p.C * f.W[x];
#endif
    if (stest > smax) {
      smax = stest;
    }
  }

  if (smax > 1.0) {
    fprintf(stderr, "Error: smax > 1.0\nsmax = %6lf \n", smax);
  }
  return smax;
}
