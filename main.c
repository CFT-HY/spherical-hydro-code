/* main.c
 * 
 * Execution entrypoint.
 */
#include "hydro.h"


int main(int argc, char *argv[])
{
  clock_t timer1, timer2;
  double main_time=0.;
  double advection_time=0;
  
  timer1=clock();
  
  fprintf(stderr,"Spherically symmetric hydro port\n");

  // Note that this is when main.c was rebuilt, not the whole thing!
  fprintf(stderr, "Built: %s %s\n", __DATE__, __TIME__);



  if(argc !=2 && argc!=3) {
    fprintf(stderr, "Usage: hydro <parameter file> [optional output file name]\n");
    return 100;
  }

  // Parse params from the filename specified on the command line
  hydro_params p = get_parameters(argv[1]);


  // factors of 1/r due to spherical geometry mean this has to scale
  // with dx to avoid disaster!
  p.xxwall = -1.0*p.dx; // -.5;

  // effective degrees of freedom gstar now an input parameter
  p.gdeg = p.gstar*M_PI*M_PI/90.0;

  // Gaussian bubble parameters:
  // needed to set info_max, gaussian bubble has largest possible crit radius
  
  double sigmlo = 2.0*sqrt(2.0)/81.0*p.alpha*p.alpha*p.alpha
    /(p.lambda*p.lambda*sqrt(p.lambda));
  
  double phimin =  ( p.alpha*p.Tconst 
		    + sqrt((p.alpha*p.Tconst)
			   *(p.alpha*p.Tconst) - 
			   4*p.lambda*p.gamma*(p.Tconst
					   *p.Tconst -
					   p.T0*p.T0)) )
    / (2*p.lambda);

  double Rlapab = 2.0*sigmlo/(Vf(p,p.Tconst,0)-Vf(p, p.Tconst, phimin));

  // Some things only become defined after 0th step so set to p.N to avoid nan's
  p.info_max=p.N;

  
  // time iterate
  int step;
  double t = 0.0;

  // space iterate
  int x;


  hydro_fields f;

  // Just runs malloc on all the fields therein
  alloc_fields(&f, p);

  fprintf(stderr, "- Allocated fields.\n");

  // For safety, set everything to zero
  zero_fields(f, p);

  fprintf(stderr, "- Zeroed fields.\n");

  // initial conditions
   create_gaussian_bubble(f, p);
  // create_fluid_blob(f,p);
  int **nb;

  nb = init_nb(p);

  fprintf(stderr, "- Initialised neighbour lookup table.\n");

  fprintf(stderr, "Initial avg energy per site: %g\n", 
	  total_energy(f, nb, p));

  // Output headers
  // printf("Step\ttime\tenergy\twallps\n");

  // Output of some field at every time step, note that we check whether
  // there has been a specific output filepath specified.

  FILE *phi_fh;
  if(argc==3){
    phi_fh=fopen(argv[2],"w");
  }
  else {
    phi_fh= fopen("field.dat","w");
  }

  // Step back for leapfrog initial conds
  evolve_backstep(f, nb, p);


  // Record how many lattice sites in output file, to keep self contained
  fwrite(&p.N, sizeof(int), 1, phi_fh);


  for(step = 0; step < p.steps; step++) {

    // Write time step, x coords and velocity field
    // in principle don't need to do it every time step
    if(step % p.interval == 0) {
      fwrite(&t, sizeof(double), 1, phi_fh);
      fwrite(f.xc, sizeof(double), p.N, phi_fh);
      fwrite(f.v, sizeof(double), p.N, phi_fh);
      fwrite(f.phi, sizeof(double), p.N, phi_fh);
      fwrite(f.T, sizeof(double), p.N, phi_fh);
    }
      
    // Do field step
    evolve_field(f, nb, p);

#ifndef SCALAR
    // Advection of state variables
    timer2=clock();
#ifdef VANLEER
    transport_E(f,nb,p);
    transport_Z(f,nb,p);
#else
    donor_E(f, nb, p);
    donor_Z(f, nb, p);
#endif //VANLEER
    advection_time+=(double)(clock()-timer2)/CLOCKS_PER_SEC;
    // Calculate EOS
    eq_of_state(f, p);

    // Do the hydro bits
    evolve_hydro(f, nb, p);

    // Solve for T
    find_Ta(f, p);
#endif // !SCALAR

    t += p.dt;

#ifdef INFOMAX
    // Set info_max to be the largest lattice index to which information
    // of the bubble can have propogated.
    p.info_max=(int)ceil((5.*Rlapab+t+p.dt)/p.dx);
    if(p.info_max > p.N){
      p.info_max=p.N;
    }
#endif //INFOMAX
    
    // Don't write to stdout too often, and don't calculate too much
    if(step % 100 == 0)
      fprintf(stderr,"%04d\t%6lf\t%6lf\t%6lf\t%6lf\t%6lf\t%6g\t%6g\n",
	      step, t,
	      total_energy(f, nb, p), 
	      wallpos(f, p),
	      get_gamma_max(f, p),
	      wallpos(f, p)/t,
	      gradient_energy(f,nb,p),
	      kinetic_energy(f,nb,p));
    
  } // main loop ends here

  fclose(phi_fh);


  dump_energy(f, nb, p);
  // Clean up memory
  free_nb(nb, p);
  free_fields(&f);

  main_time+=(double)(clock()-timer1)/CLOCKS_PER_SEC;

  fprintf(stderr,"Time in main: %f s\n Time in advection %f s\n",
	  main_time, advection_time);
  
  return 0;
}
