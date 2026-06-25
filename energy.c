/** @file energy.c
 *
 * Calculation of total energy and related quantities.
 */
#include "hydro.h"

#if DIM==1 && defined(PERIODIC_BC)
#warning energy.c contains volume factors that do not respect PBC's!!!
#endif

/** Compute the total internal energy density of the system.
 *
 * Total (field+fluid) energy. Borrowed directly from the
 * 1+1D spherical fortran code, which might explain the strange
 * way of performing the calculation.
 */
double total_energy(hydro_fields f, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for (x = 1; x <= p.L; x++) {
    // vol = f.xe[x] * f.xe[x] * f.xe[x] - f.xe[x - 1] * f.xe[x - 1] * f.xe[x - 1];
    vol = VOL_FAC(f.xe[x]) - VOL_FAC(f.xe[x-1]);

    // rest energy
    restE += f.E[x] / f.W[x] * vol;

    // kinetic energy
    kinE += f.kappa[x] * f.E[x] / f.W[x] * (f.W[x] * f.W[x] - 1.0) * vol;

    // momentum squared (scalar field kinetic energy)
    kinphi += 0.5 * f.pi_future[x] * f.pi_future[x] * vol;

    // gradient term
    grdphi += 0.125 * ((f.phi[x + 1] - f.phi[x - 1]) / p.dx) *
              ((f.phi[x + 1] - f.phi[x - 1]) / p.dx) * vol;
  }

  // Cast here
  // vol = (double)(f.xe[p.L] * f.xe[p.L] * f.xe[p.L]);
  vol = (double)(VOL_FAC(f.xe[p.L]));

  Etot = (restE + kinE + kinphi + grdphi);

  return Etot / vol;
}

/** Compute the rest energy in the fluid.
 */
double rest_energy(hydro_fields f, hydro_params p) {

  int x;

  double vol;

  double restE = 0.0;

  for(x = 1; x <= p.L; x++) {
/*    vol = f.xe[x]*f.xe[x]*f.xe[x]
      - f.xe[x-1]*f.xe[x-1]*f.xe[x-1]; */
    vol = VOL_FAC(f.xe[x]) - VOL_FAC(f.xe[x-1]);

    // rest energy
    restE += f.E[x]/f.W[x]*vol;

  }

  // Cast here
//  vol = (double)(f.xe[p.L-1]*f.xe[p.L-1]*f.xe[p.L-1]);
  vol = (double)(VOL_FAC(f.xe[p.L]));

  //  return Etot/vol;

 // return kinE/restE;
  return restE/vol;


}

/** Compute the total kinetic energy in the fluid.
 */
double kinetic_energy(hydro_fields f, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for (x = 1; x <= p.L; x++) {
    // vol = f.xe[x] * f.xe[x] * f.xe[x] - f.xe[x - 1] * f.xe[x - 1] * f.xe[x - 1];
    vol = VOL_FAC(f.xe[x]) - VOL_FAC(f.xe[x-1]);

    // rest energy
    restE += f.E[x] / f.W[x] * vol;

    // kinetic energy
    kinE += f.kappa[x] * f.E[x] / f.W[x] * (f.W[x] * f.W[x] - 1.0) * vol;

    // momentum squared (scalar field kinetic energy)
    //    kinphi += 0.5*f.pi_future[x]*f.pi_future[x]*vol;

    // gradient term
    //    grdphi += 0.125*((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)
    //      *((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)*vol;
  }

  // Cast here
  // vol = (double)(f.xe[p.L] * f.xe[p.L] * f.xe[p.L]);
  vol = (double)(VOL_FAC(f.xe[p.L]));

  Etot = (restE + kinE + kinphi + grdphi);

  //  return Etot/vol;

//  return kinE / restE;
  return kinE/vol;
}

/** Compute the energy in gradients of phi.
 */
double gradient_energy(hydro_fields f, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for (x = 1; x <= p.L; x++) {
    // vol = f.xe[x] * f.xe[x] * f.xe[x] - f.xe[x - 1] * f.xe[x - 1] * f.xe[x - 1];
    vol = VOL_FAC(f.xe[x]) - VOL_FAC(f.xe[x-1]);

    // rest energy
    restE += f.E[x] / f.W[x] * vol;

    // kinetic energy
    //    kinE += f.kappa[x]*f.E[x]/f.W[x]*(f.W[x]*f.W[x]-1.0)*vol;

    // momentum squared (scalar field kinetic energy)
    //    kinphi += 0.5*f.pi_future[x]*f.pi_future[x]*vol;

    // gradient term
    grdphi += 0.125 * ((f.phi[x + 1] - f.phi[x - 1]) / p.dx) *
              ((f.phi[x + 1] - f.phi[x - 1]) / p.dx) * vol;
  }

  // Cast here
  // vol = (double)(f.xe[p.L] * f.xe[p.L] * f.xe[p.L]);
  vol = (double)(VOL_FAC(f.xe[p.L]));

  Etot = (restE + kinE + kinphi + grdphi);

  //  return Etot/vol;

#ifndef SCALAR
  // not sure why divide by restE here, but ok
  // if you want the actual gradient energy, remove the division
//  return grdphi / restE;
  return grdphi/vol;
#else
  return grdphi;
#endif
}

/** Print out all arrays to stdout!
 */
void dump_energy(hydro_fields f, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for (x = 1; x <= p.L; x++) {
    //vol = f.xe[x] * f.xe[x] * f.xe[x] - f.xe[x - 1] * f.xe[x - 1] * f.xe[x - 1];
    vol = VOL_FAC(f.xe[x]) - VOL_FAC(f.xe[x-1]);

    // rest energy
    restE = f.E[x] / f.W[x] * vol;

    // kinetic energy
    kinE = f.kappa[x] * f.E[x] / f.W[x] * (f.W[x] * f.W[x] - 1.0) * vol;

    // momentum squared (scalar field kinetic energy)
    kinphi = 0.5 * f.pi_future[x] * f.pi_future[x] * vol;

    // gradient term
    grdphi = 0.125 * ((f.phi[x + 1] - f.phi[x - 1]) / p.dx) *
             ((f.phi[x + 1] - f.phi[x - 1]) / p.dx) * vol;

    //    printf("%lf %lf %lf %lf %lf %lf\n", f.xe[x], restE, kinE, kinphi,
    //    grdphi, f.phi[x]);

    printf("%lf %lf %lf %lf %lf %lf %lf %lf %lf\n", f.xe[x], f.E[x], f.Z[x],
           f.v[x], f.phi[x], f.phiold[x], f.pi[x], f.T[x], f.p[x]);
  }
}
