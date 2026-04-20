/** @file main.c
 *
 * Execution entrypoint.
 */
#include "hydro.h"

const gsl_rng_type *Type = NULL;
gsl_rng *r = NULL;

int main(int argc, char *argv[]) {

  fprintf(stderr, "Spherically symmetric hydro port\n");

  // Note that this is when main.c was rebuilt, not the whole thing!
  fprintf(stderr, "Built: %s %s\n", __DATE__, __TIME__);

  if (argc != 2) {
    fprintf(stderr, "Usage: hydro <parameter file>\n");
    return 100;
  }

  // Parse params from the filename specified on the command line
  hydro_params p = get_parameters(argv[1]);

  // Setting the random number generator and the seed
  Type = gsl_rng_rand48;
  r = gsl_rng_alloc(Type);
  gsl_rng_set(r, p.seed);

  // factors of 1/r due to spherical geometry mean this has to scale
  // with dx to avoid disaster!
  p.xxwall = -1.0 * p.dx; // must not be -.5;

  // effective degrees of freedom gstar now an input parameter
  p.gdeg = p.gstar * M_PI * M_PI / 90.0;

  // Some things only become defined after 0th step so set to p.L to avoid nan's
  p.info_max = p.L;

  // time iterate
  int step;
  double t = 0.0;

  // space iterate
  //  int x;

  hydro_fields f;

  // Just runs malloc on all the fields therein
  alloc_fields(&f, p);

  fprintf(stderr, "- Allocated fields.\n");

  // For safety, set everything to zero
  zero_fields(f, p);

  fprintf(stderr, "- Zeroed fields.\n");

  // initial conditions
  if (p.initial == INIT_TANH) {
    create_tanh_bubble(f, p);
  } else if (p.initial == INIT_GAUSS) {
    create_gaussian_bubble(f, p);
  }
  // adding in the droplet
  else if (p.initial == INIT_DROPLET) {
    create_tanh_droplet(f, p);
  }
  // this should never happen, but just in case:
  else {
    fprintf(stderr, "Error: Did not set initial shape. \n");
    exit(2);
  }
  // create_fluid_blob(f,p);

  halo_all_fields(f, p);

  fprintf(stderr, "Initial avg energy per site: %g\n", total_energy(f, p));

  // Output of some field at every time step, note that we check whether
  // there has been a specific output filepath specified.

  /*
  FILE *phi_fh;
  if (argc == 3) {
    phi_fh = fopen(argv[2], "w");
  } else {
    phi_fh = fopen("field.dat", "w");
  }
  */

  FILE *fp_timeseries;

  if (!strcasecmp(p.timeseriesfile, "stdout")) {
    fp_timeseries = stdout;
  } else if (!strcasecmp(p.timeseriesfile, "stderr")) {
    fp_timeseries = stderr;
  } else {
    fp_timeseries = fopen(p.timeseriesfile, "w");

    if (fp_timeseries == NULL) {
      fprintf(stderr, "unable to access time series file %s\n",
              p.timeseriesfile);
      exit(101);
    }
  }

  // Print headers for the data, positioning fine-tuned s.t. \t = 4
  fprintf(fp_timeseries,
          "step\ttime\t    \ttotal energy\twallpos \tgamma_max \ts_max "
          "\t\tT_min \t\twallpos/time\tgradient energy kinetic energy\n");

  FILE *fp_lineout;

  fp_lineout = fopen(p.lineoutfile, "w");

  if (fp_lineout == NULL) {
    fprintf(stderr, "unable to access line out file %s\n", p.lineoutfile);
    exit(101);
  }

  // Step back for leapfrog initial conds
  evolve_backstep(f, p);

  // Record how many lattice sites in output file, to keep self contained
  fwrite(&p.L, sizeof(int), 1, fp_lineout);

  for (step = 0; step < p.steps; step++) {

    // Write time step, x coords and velocity field
    // in principle don't need to do it every time step
    if (step % p.lineoutinterval == 0) {
      fwrite(&t, sizeof(double), 1, fp_lineout);
      // need to shift because the zero index of these arrays is the halo
      fwrite(&f.xc[1], sizeof(double), p.L, fp_lineout);
      fwrite(&f.v[1], sizeof(double), p.L, fp_lineout);
      fwrite(&f.phi[1], sizeof(double), p.L, fp_lineout);
      fwrite(&f.T[1], sizeof(double), p.L, fp_lineout);
#ifdef WITH_E
      fwrite(&f.E[1], sizeof(double), p.L, fp_lineout);
#endif // WITH_E
    }

    // Do field step
    evolve_field(f, p);

#ifndef SCALAR
    // Advection of state variables

#ifdef VANLEER
    van_leer_E(f, p);
    van_leer_Z(f, p);
#else
    donor_E(f, p);
    donor_Z(f, p);
#endif // VANLEER

    // Calculate EOS
    eq_of_state(f, p);

    // Do the hydro bits
    evolve_hydro(f, p);

    // Solve for T
    find_Ta(f, p);
#endif // !SCALAR

    t += p.dt;

#ifdef INFOMAX
    // Set info_max to be the largest lattice index to which information
    // of the bubble can have propagated.
    p.info_max = (int)ceil((5. * p.R_scaled + t + p.dt) / p.dx);
    if (p.info_max > p.L) {
      p.info_max = p.L;
    }
#endif // INFOMAX

    // Don't write to stdout too often, and don't calculate too much
    if (step % p.timeseriesinterval == 0) {
      fprintf(fp_timeseries,
              "%04d\t%6lf\t%6lf\t%6lf\t%6lf\t%6lf\t%6lf\t%6lf\t%6g\t%6g\n",
              step, t, total_energy(f, p), wallpos(f, p), get_gamma_max(f, p),
              get_s_max(f, p), get_T_min(f, p), wallpos(f, p) / t,
              gradient_energy(f, p), kinetic_energy(f, p));
      fflush(fp_timeseries);
    }
    fprintf(stderr, "step=%d: ", step);

  } // main loop ends here

  fclose(fp_timeseries);
  fclose(fp_lineout);

  /*
  // Header for the energy, again very annoying
  fprintf(stderr, "Dump energy \nx_e\t E    \t  Z  \t   v  \t    phi      "
                  "phi_old  phi_dot  T  \tp\n");
  // Energy at the end of the simulation, as in energy.c
  dump_energy(f, p);
  */

  // Clean up memory
  free_fields(&f);

  return 0;
}
