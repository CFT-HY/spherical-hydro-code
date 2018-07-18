/* output.c
 * 
 * Things that we could in principle calculate offline, but
 * that are nice to know.
 */
#include "hydro.h"

/* double wallpos(...)
 *
 * Estimated position of wall.
 * Straight from fortran _BUT_ no interpolation of position.
 */
double wallpos(hydro_fields f, hydro_params p) {

  int x, xmax;

  double Vmax, Vtest;

  Vmax = Vf(p, f.T[0], f.phi[0]);
  xmax = 0;

  // Just search for maxmimum
  for(x = 1; x < p.N; x++) {
    Vtest = Vf(p, f.T[x], f.phi[x]);
    if(Vtest > Vmax) {
      xmax = x;
      Vmax = Vtest;
    }
  }

  return f.xc[xmax];

}


double get_gamma_max(hydro_fields f, hydro_params p) {

  int x;

  double gmax = f.gb[0];
  double gtest;

  for(x=1;x<p.N;x++) {
    gtest = f.gb[x];
    if(gtest > gmax) {
      gmax = gtest;
    }
  }

  return gmax;
}

double get_T_min(hydro_fields f, hydro_params p) {

  int x;

  double Tmin = f.T[0];
  double Ttest;

  for(x=1;x<p.N;x++) {
    Ttest = f.T[x];
    if(Ttest < Tmin) {
      Tmin = Ttest;
    }
  }

  return Tmin;
}



double get_s_max(hydro_fields f, hydro_params p) {

  int x;

#ifdef DIMENSIONLESS
    double smax = 0.5*p.dt*(p.C*f.phi[0]*f.phi[0]/f.T[0])*f.gb[0];
#else
    double smax = 0.5*p.dt*p.C*f.gb[0];
#endif
    double stest;
    
    for(x=1;x<p.N;x++) {
#ifdef DIMENSIONLESS
      stest = 0.5*p.dt*(p.C*f.phi[x]*f.phi[x]/f.T[x])*f.gb[x];
#else
      stest = 0.5*p.dt*p.C*f.gb[x];
#endif
      if(stest > smax) {
	smax = stest;
      }
    }

    if(smax > 1.0) {
      fprintf(stderr,"Error: smax > 1.0\nsmax = %6lf \n", smax);
    }
    return smax;
}
