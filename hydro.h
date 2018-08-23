/* hydro.h
 *
 * Header file for C port of 1D spherical hydro code.
 */
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <strings.h>
#include <unistd.h>
#include <time.h>

typedef struct {
  double dx;
  double dt;
  int N;
  int steps;
  int interval;

  // Artificial viscosity coefficients from W&M.
  double k1;
  double k2;
  double k3;
  
  double C;

  /*
  double Lheat;
  double sigma;
  double lcorr;
  */

  // Bubble profile parameters


  
  // Surface tension for the bubble. (Only used for profile)
  double surface_tension;

  /** Value of phi at the center of the nucleated bubble.
   *
   * Read from the parameter file, if given as <=0 default to broken 
   * phase value.
   */
  double phimin;

  /** Critical radius of the bubble.
   *
   * Read from the parameter file, if given as <=0 default to:
   * 
   * R_c= -2\sigma/V(\phi_b,T_N)
   *
   */
  double R_critical;

  // Scale factor for bubble radius
  double scale;
  
  /** Scaled version of the critical radius.
   *
   * Used to stop bubbles from collapsing when necessary.
   */
  double R_scaled;
  
  // The following parameters are calculated
  double xxwall;

  double alpha;
  double lambda;
  double gamma;

  double gstar;

  double gdeg;

  double T0;
  double Tconst;

  // Constant in potential calculated
  // s.t V(phi_b,T=0)=0. 
  double V0;


  
  // This parameter is updated each step and gives the largest lattice index
  // to be evolved at each step given that information cannot travel faster
  // than the speed of light.
  // Set to be the mainimum of p.N and int(ceil((5.*Rlapab+t+p.dt)/p.dx))
  // if INFOMAX is defined - otherwise just p.N
  int info_max;

#ifdef BAG
  // Broken phase value of phi in the bag model.
  double phi_0;
#endif //BAG
  
} hydro_params;

typedef struct {
  double *phi;
  double *pi;
  double *pifull;
  double *xe;
  double *xc;
  double *T;
  double *U;
  double *kappa;
  double *phiold;
  double *p;
  double *E;
  double *Z;
  double *v;
  double *gb;
} hydro_fields;


// alloc.c

void alloc_fields(hydro_fields *f, hydro_params p);
void zero_fields(hydro_fields f, hydro_params p);
void free_fields(hydro_fields *f);
int **init_nb(hydro_params p);
void free_nb(int **nb, hydro_params p);

// evolve.c

void evolve_backstep(hydro_fields f, int **nb, hydro_params p);
void evolve_field(hydro_fields f, int **nb, hydro_params p);
void evolve_hydro(hydro_fields f, int **nb, hydro_params p);


// potential.c

double Vf(hydro_params p, double T, double this_phi);
double Vdf(hydro_params p, double T, double this_phi);
double VTf(hydro_params p, double T, double this_phi);
double VTTf(hydro_params p, double T, double this_phi);
void Vpot(hydro_params p, double *T, double *phi, double *Vprecalc);
void Vdpot(hydro_params p, double *T, double *phi, double *Vprecalc);


// energy.c

double total_energy(hydro_fields f, int **nb, hydro_params p);
double gradient_energy(hydro_fields f, int **nb, hydro_params p);
double kinetic_energy(hydro_fields f, int **nb, hydro_params p);

void dump_energy(hydro_fields f, int **nb, hydro_params p);


// eos.c

void find_Ta(hydro_fields f, hydro_params p);
void eq_of_state(hydro_fields f, hydro_params p);

// transport.c

void donor_E(hydro_fields f, int **nb, hydro_params p);
void donor_Z(hydro_fields f, int **nb, hydro_params p);
void transport_E(hydro_fields f, int **nb, hydro_params p);
void transport_Z(hydro_fields f, int **nb, hydro_params p);

// initial.c

void create_1D_bubble(hydro_fields f, hydro_params p);
double psibar(double x, double lbar);
void create_gaussian_bubble(hydro_fields f, hydro_params p);
void create_fluid_blob(hydro_fields f, hydro_params p);


// output.c

double wallpos(hydro_fields f, hydro_params p);
double get_gamma_max(hydro_fields f, hydro_params p);
double get_s_max(hydro_fields f, hydro_params p);
double get_T_min(hydro_fields f, hydro_params p);

// parameters.c

hydro_params get_parameters(char *infile);
