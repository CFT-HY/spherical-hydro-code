/* eos.c
 * 
 * Calculations of the equation of state and T
 */
#include "hydro.h"


// Straight fortran port
void find_Ta(hydro_fields f, hydro_params p) {

  int x;

  double Tfix;

  for(x=0; x<p.info_max; x++) {
#ifdef BAG
    // Second term in power is just the potential,
    // should we just create an array here?
    Tfix = (f.E[x]/f.gb[x]
	       - ( 0.5*p.gamma*f.phi[x]*f.phi[x]
		   - p.alpha*f.phi[x]*f.phi[x]*f.phi[x]/3.0
		   + 0.25*p.lambda*f.phi[x]*f.phi[x]*f.phi[x]*f.phi[x]
		   + p.V0))
	       /(3.*(p.gdeg + p.V0*f.phi[x]*f.phi[x]*(2*f.phi[x]/p.phi_0 - 3.)
		     /(p.phi_0*p.phi_0)));
    if(Tfix < 0){
      fprintf(stderr,"Tfix -ve at (%d) \n"
	      "Tfix = %f \n W = %f \n phi = %f \n E=%f \n",
	      x,Tfix,f.gb[x],f.phi[x],f.E[x]);
    }
    
    f.T[x]=pow(Tfix , 0.25);
#else
    /*
     * NaN's happen when Tfix goes negative,
     * they then spread out from here.
     */
    Tfix = 0.25*p.gamma*p.gamma*f.phi[x]*f.phi[x]*f.phi[x]*f.phi[x]
      - 12.0*p.gdeg*(0.25*p.lambda*f.phi[x]*f.phi[x]*f.phi[x]*f.phi[x]
		     +p.V0
		     - 0.5*p.gamma*p.T0*p.T0*f.phi[x]*f.phi[x]
		     - f.E[x]/f.gb[x]);

    //    if(Tfix < 0)
    //      Tfix = 0.0;

    f.T[x] = sqrt(1.0/6.0/p.gdeg * (0.5*p.gamma*f.phi[x]*f.phi[x] + sqrt(Tfix)));
#endif // BAG
  }
}


// Straight fortran port
void eq_of_state(hydro_fields f, hydro_params p) {

  int x;

  /*
   * Getting some space on the heap takes time -- but then, not sure 
   * Vpot call is most efficient either (cannot fuse loops between find_Ta,
   * Vpot and this function. Will get rid of both simultaneously.
   */
  double *Vnew = (double *) malloc(p.N*sizeof(double));

  double tolE = 1e-3;

  find_Ta(f, p);

  Vpot(p, f.T, f.phi, Vnew);

  for(x = 0; x < p.info_max; x++) {
    /*
    if(f.E[x] < tolE*f.gb[x]*3.0*p.gdeg*f.T[x]*f.T[x]*f.T[x]*f.T[x]) {
      fprintf(stderr,"E getting dangerously small due to -ve V cont.\n");
      exit(100);
    }
    */
    
    f.p[x] = p.gdeg*f.T[x]*f.T[x]*f.T[x]*f.T[x] - Vnew[x];
    f.kappa[x] = 1.0 + f.gb[x]*f.p[x]/f.E[x];
  }
  
  free(Vnew);

}
