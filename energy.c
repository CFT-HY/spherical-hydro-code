/* energy.c
 *
 * Calculation of total energy and related quantities.
 */
#include "hydro.h"


// straight from fortran, slightly verbose way of doing it!
double total_energy(hydro_fields f, int **nb, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for(x = 0; x < p.N; x++) {
    vol = f.xe[x]*f.xe[x]*f.xe[x] 
      - f.xe[nb[x][1]]*f.xe[nb[x][1]]*f.xe[nb[x][1]];

    // rest energy
    restE += f.E[x]/f.gb[x]*vol;

    // kinetic energy
    kinE += f.kappa[x]*f.E[x]/f.gb[x]*(f.gb[x]*f.gb[x]-1.0)*vol;

    // momentum squared (scalar field kinetic energy)
    kinphi += 0.5*f.pifull[x]*f.pifull[x]*vol;

    // gradient term
    grdphi += 0.125*((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)
      *((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)*vol;

  }

  // Cast here
  vol = (double)(f.xe[p.N-1]*f.xe[p.N-1]*f.xe[p.N-1]);

  Etot = (restE+kinE+kinphi+grdphi);

  return Etot/vol;



}




// straight from fortran, slightly verbose way of doing it!
double kinetic_energy(hydro_fields f, int **nb, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for(x = 0; x < p.N; x++) {
    vol = f.xe[x]*f.xe[x]*f.xe[x] 
      - f.xe[nb[x][1]]*f.xe[nb[x][1]]*f.xe[nb[x][1]];

    // rest energy
    restE += f.E[x]/f.gb[x]*vol;

    // kinetic energy
    kinE += f.kappa[x]*f.E[x]/f.gb[x]*(f.gb[x]*f.gb[x]-1.0)*vol;

    // momentum squared (scalar field kinetic energy)
    //    kinphi += 0.5*f.pifull[x]*f.pifull[x]*vol;

    // gradient term
    //    grdphi += 0.125*((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)
      //      *((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)*vol;

  }

  // Cast here
  vol = (double)(f.xe[p.N-1]*f.xe[p.N-1]*f.xe[p.N-1]);

  Etot = (restE+kinE+kinphi+grdphi);

  //  return Etot/vol;

  return kinE/restE;


}


// straight from fortran, slightly verbose way of doing it!
double gradient_energy(hydro_fields f, int **nb, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for(x = 0; x < p.N; x++) {
    vol = f.xe[x]*f.xe[x]*f.xe[x] 
      - f.xe[nb[x][1]]*f.xe[nb[x][1]]*f.xe[nb[x][1]];

    // rest energy
    restE += f.E[x]/f.gb[x]*vol;

    // kinetic energy
    //    kinE += f.kappa[x]*f.E[x]/f.gb[x]*(f.gb[x]*f.gb[x]-1.0)*vol;

    // momentum squared (scalar field kinetic energy)
    //    kinphi += 0.5*f.pifull[x]*f.pifull[x]*vol;

    // gradient term
    grdphi += 0.125*((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)
      *((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)*vol;

  }

  // Cast here
  vol = (double)(f.xe[p.N-1]*f.xe[p.N-1]*f.xe[p.N-1]);

  Etot = (restE+kinE+kinphi+grdphi);

  //  return Etot/vol;

#ifndef SCALAR
  // not sure why divide by restE here, but ok
  // if you want the actual gradient energy, remove the division
  return grdphi/restE;
#else
  return grdphi;
#endif

}
    


// straight from fortran, slightly verbose way of doing it!
void dump_energy(hydro_fields f, int **nb, hydro_params p) {

  int x;

  double vol;

  double Etot = 0.0;
  double restE = 0.0;
  double kinE = 0.0;
  double kinphi = 0.0;
  double grdphi = 0.0;

  for(x = 0; x < p.N; x++) {
    vol = f.xe[x]*f.xe[x]*f.xe[x] 
      - f.xe[nb[x][1]]*f.xe[nb[x][1]]*f.xe[nb[x][1]];

    // rest energy
    restE = f.E[x]/f.gb[x]*vol;

    // kinetic energy
    kinE = f.kappa[x]*f.E[x]/f.gb[x]*(f.gb[x]*f.gb[x]-1.0)*vol;

    // momentum squared (scalar field kinetic energy)
    kinphi = 0.5*f.pifull[x]*f.pifull[x]*vol;

    // gradient term
    grdphi = 0.125*((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)
      *((f.phi[nb[x][0]] - f.phi[nb[x][1]])/p.dx)*vol;

    //    printf("%lf %lf %lf %lf %lf %lf\n", f.xe[x], restE, kinE, kinphi, grdphi, f.phi[x]);

    printf("%lf %lf %lf %lf %lf %lf %lf %lf %lf\n", f.xe[x], f.E[x], f.Z[x], f.v[x],
	   f.phi[x], f.phiold[x], f.pi[x], f.T[x], f.p[x]);
  }




}
			    
