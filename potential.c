/* potential.c
 *
 * The potential, and various derivatives thereof.
 */
#include "hydro.h"


// Potential
double Vf(hydro_params p, double T, double this_phi) {
#ifdef TINDEP
  return 0.5*p.gamma*(p.Tconst*p.Tconst - p.T0*p.T0)*this_phi*this_phi
    - p.alpha*p.Tconst*this_phi*this_phi*this_phi/3.0
    + 0.25*p.lambda*this_phi*this_phi*this_phi*this_phi
    + p.V0;
#else
  return  0.5*p.gamma*(T*T - p.T0*p.T0)*this_phi*this_phi
    - p.alpha*T*this_phi*this_phi*this_phi/3.0
    + 0.25*p.lambda*this_phi*this_phi*this_phi*this_phi
    + p.V0;
#endif // TINDEP
}


// First derivative wrt phi
double Vdf(hydro_params p, double T, double this_phi) {
#ifdef TINDEP
  return p.gamma*(p.Tconst*p.Tconst - p.T0*p.T0)*this_phi
    - p.alpha*p.Tconst*this_phi*this_phi
    + p.lambda*this_phi*this_phi*this_phi;
#else
  return p.gamma*(T*T - p.T0*p.T0)*this_phi
    - p.alpha*T*this_phi*this_phi
    + p.lambda*this_phi*this_phi*this_phi;
#endif
}


// First derivative wrt T
double VTf(hydro_params p, double T, double this_phi) {
#ifdef TINDEP
  return 0.;
#else
  return p.gamma*T*this_phi*this_phi 
    - p.alpha*this_phi*this_phi*this_phi/3.0;
#endif // TINDEP
}


// Second derivative wrt T
double VTTf(hydro_params p, double T, double this_phi) {
#ifdef TINDEP
  return 0.;
#else
  return p.gamma*this_phi*this_phi;
#endif // TINDEP
}


/*  Vpot(...)
 *
 * Calculate potential for all sites. Except that doing it this way
 * does not encourage the compiler to fuse the loops.
 */
void Vpot(hydro_params p,
	  double *T,
	  double *phi, double *Vprecalc) {
  int x;

  for(x=0; x<p.info_max; x++)  {
    Vprecalc[x] = Vf(p, T[x], phi[x]);
  }
}


/* Vdpot(...)
 *
 * Calculate first deriviative of potential wrt phi for all sites.
 */
void Vdpot(hydro_params p,
	    double *T,
	    double *phi, double *Vprecalc) {
  int x;

  for(x=0; x<p.info_max; x++)  {
    Vprecalc[x] = Vdf(p, T[x], phi[x]);
  }
}
