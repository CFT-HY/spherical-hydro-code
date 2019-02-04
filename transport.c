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
void donor_E(hydro_fields f, int **nb, hydro_params p) {

  double s = p.dt/p.dx;

  int x;

  // Flux field
  double *F = (double *) malloc(p.L*sizeof(double));
  // (Slow: see comments about this in eos.c)



  // Calculate flux
  // see advection chapter (4) PDF included
  for(x = 0; x < p.info_max; x++) {
    if(f.v[x] >= 0.0)
      F[x] = f.v[x]*f.xe[x]*f.xe[x]*f.E[x];
    else
      F[x] = f.v[x]*f.xe[x]*f.xe[x]*f.E[nb[x][0]];
  }

  // BC's wrap
  F[0] = 0.0;


  for(x = 0; x < p.info_max; x++)
    f.E[x] = f.E[x] - s*(F[x] - F[nb[x][1]])/(f.xc[x]*f.xc[x]);
  

  //E[0] does not get updated (zone centred, formally at r=0)
  // - implement dE/dr = 0 at origin. MBH 25.11.18
  f.E[0] = f.E[1];
  
  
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
void donor_Z(hydro_fields f, int **nb, hydro_params p) {

  double s = p.dt/p.dx;

  double vc;
  int x;

  double *F = (double *)malloc(p.L*sizeof(double));

  for(x=0; x<p.info_max; x++) {
    vc = 0.5*(f.v[nb[x][1]] + f.v[x]);

    if(vc >= 0.0)
      F[x] = vc*f.xc[x]*f.xc[x]*f.Z[nb[x][1]];
    else
      F[x] = vc*f.xc[x]*f.xc[x]*f.Z[x];
  }

  for(x=0; x<p.info_max; x++)
    f.Z[x] = f.Z[x] - s*(F[nb[x][0]] - F[x])/(f.xe[x]*f.xe[x]);

  // BC's wrap
  f.Z[0] = 0.0;

  free(F);

}




/** Advection for `f.E` using Van Leer.
 *
 */
void van_leer_E(hydro_fields f, int **nb, hydro_params p) {

  int x;

  double *F = (double *)malloc(p.L*sizeof(double));
  double *delta = (double *)malloc(p.L*sizeof(double));

  double s = p.dt/p.dx;
  
  double r;

  for(x = 0; x < p.info_max; x++) {
    r = (f.E[x] - f.E[nb[x][1]])*(f.E[nb[x][0]] - f.E[x]);

    if(r > 0)
      delta[x] = 2*r/(f.E[nb[x][0]] - f.E[nb[x][1]]);
    else
      delta[x] = 0.0;

  }

  delta[0] = 0.0;

  for(x = 0; x < p.info_max; x++) {
    if(f.v[x] > 0)
      F[x] = f.v[x]*f.xe[x]*f.xe[x]*(f.E[x] 
				     + 0.5*(1.0-f.v[x]*s)*delta[x]);
    else
      F[x] = f.v[x]*f.xe[x]*f.xe[x]*(f.E[nb[x][0]] 
				     - 0.5*(1.0+f.v[x]*s)*delta[nb[x][0]]);
  }

  F[0] = 0.0;  

  // "Advect D"
  for(x = 0; x < p.info_max; x++)
    f.E[x] = f.E[x] - s*(F[x] - F[nb[x][1]])/(f.xc[x]*f.xc[x]);

  //E[0] does not get updated (zone centred, formally at r=0)
  // - implement dE/dr = 0 at origin. MBH 25.11.18
  f.E[0] = f.E[1];
  
  free(delta);
  free(F);
}







/** Advection for `f.Z` using Van Leer.
 *
 */
void van_leer_Z(hydro_fields f, int **nb, hydro_params p) {

  int x;

  double *F = (double *)malloc(p.L*sizeof(double));
  double *delta = (double *)malloc(p.L*sizeof(double));

  double s = p.dt/p.dx;
  
  double r;
  double vc;

  for(x=0; x<p.info_max; x++) {
    r = (f.Z[x] - f.Z[nb[x][1]])*(f.Z[nb[x][0]] - f.Z[x]);

    if(r>0)
      delta[x] = 2*r/(f.Z[nb[x][0]] - f.Z[nb[x][1]]);
    else
      delta[x] = 0.0;

  }

  // Probably not
  //  delta[0] = 0.0;

  for(x = 0; x < p.info_max; x++) {
    vc = 0.5*(f.v[nb[x][1]] + f.v[x]);

    if(vc > 0)
      F[x] = vc*f.xc[x]*f.xc[x]*(f.Z[nb[x][1]] 
				 + 0.5*(1.0-vc*s)*delta[nb[x][1]]);
    else
      F[x] = vc*f.xc[x]*f.xc[x]*(f.Z[nb[x][0]]
				 - 0.5*(1.0+vc*s)*delta[x]);
  }

  F[0] = 0.0;  

  // "Advect Z"
  for(x = 0; x < p.info_max; x++)
    f.Z[x] = f.Z[x] - s*(F[nb[x][0]] - F[x])/(f.xe[x]*f.xe[x]);




  free(delta);
  free(F);
}
