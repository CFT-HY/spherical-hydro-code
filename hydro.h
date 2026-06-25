/** @file hydro.h
 *
 * Header file for C port of 1D spherical hydro code.
 *
 * Contains the structs `hydro_params` and `hydro_fields`.
 * Also contains prototypes for all functions in the code.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <time.h>
#include <unistd.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>

/** Struct containing parameters that are not changed during the
 * simulation.
 *
 * Stores the parameters, including:
 * - physics (supplied and derived quantities)
 * - lattice geometry
 */

#ifndef DIM
#define DIM 3
#endif

#ifndef SURF_FAC
#if DIM==1
#define SURF_FAC(x) 1.0
#elif DIM==2
#define SURF_FAC(x) x
#elif DIM==3
#define SURF_FAC(x) (x*x)
#else
#error DIM must be 1, 2, or 3
#endif
#endif

#ifndef VOL_FAC
#if DIM==1
#define VOL_FAC(x) x
#elif DIM==2
#define VOL_FAC(x) (x*x)
#elif DIM==3
#define VOL_FAC(x) (x*x*x)
#else
#error DIM must be 1, 2, or 3
#endif
#endif

typedef struct {
  /** Lattice spacing.
   */
  double dx;

  /** Timestep interval.
   */
  double dt;

  /** Random number seed.
   */
  int seed;

  /** Fractional size of the scalar field fluctuations.
   */
  double noise;

  /** Number of lattice sites.
   */
  int L;

  /* Number of timesteps in the simulation.
   */
  int steps;

  /** How frequently to save time series data.
   */
  int timeseriesinterval;

  /** And how frequently to save 'lineout' data (field and fluid profiles)
   */
  int lineoutinterval;

  /** Filename for the timeseries data
   */
  char timeseriesfile[200];

  /** Filename for the lineout data
   */
  char lineoutfile[200];

  /** Artificial viscosity parameter.
   */
  double Cav;

  /** C aka \f$ \eta \f$, the field viscosity
   */
  double C;

  // Bubble profile parameters

  /** Surface tension \f$ \sigma \f$ for the bubble.
   *
   *  \f[
   *  \sigma=\frac{2\sqrt{2}}{81}\frac{A^3}{\lambda^{5/2}}T_c^3
   *  \f]
   *
   *  For bag model
   *  \f[
   *  \sigma=\frac{\left(\alpha \left(\alpha + \sqrt{\alpha^2 - 4 \gamma
   * \lambda}
   *                                  \right) -2\gamma \lambda \right)^{3/2}}
   *              {24 \lambda^{5/2}}
   *  \f]
   */
  double surface_tension;

  /** Value of `phi` at the center of the nucleated bubble.
   *
   * Read from the parameter file, if given as <=0 default to broken
   * phase value at \f$T=T_N\f$.
   */
  double phimin;

  /** Critical radius of the bubble \f$ R_c \f$.
   *
   * Read from the parameter file, if given as <=0 default to:
   * \f[
   * R_c= -\dfrac{2\sigma}{-V(\phi_b,T_N)}
   * \f]
   */
  double R_critical;

  /** Scaled version of the critical radius.
   *
   * Used to stop bubbles from collapsing when necessary.
   */
  double R_scaled;

  /** Used to rescale bubble size
   */
  double scale;

  double xxwall;

  /** Cubic potential parameter \f$ A \f$.
   */
  double alpha;

  /** Quartic potential parameter \f$ \lambda \f$.
   */
  double lambda;

  /** Quadratic potential parameter \f$ \gamma \f$.
   */
  double gamma;

  /** Nucleation temperature \f$ T_N \f$ used to initialise the
   *  simulation.
   */
  double Tconst;

#ifdef RIEMANN
  /** Interior temperature of heated region
   */
  double Tin;
#endif

  /** Potential parameter \f$ T_0 \f$ which corresponds to the
   *  temperature at which the transition is no longer first order.
   *  (Not used in BAG model).
   */
  double T0;

  /** Effective degrees of freedom.
   */
  double gstar;

  /** `gdeg` is `gstar` scaled by \f$ (\pi^2/90) \f$.
   */
  double gdeg;

  /** Constant in potential term.
   *
   * Calculated s.t \f$V(\phi_b,T=0)=0\f$
   * or s.t \f$ V_B(\phi_b)=0\f$ for BAG
   */
  double V0;
#ifdef BAG
  /** Broken phase value of phi in the bag model.
   */
  double phi_0;
#endif // BAG

  /** This parameter is updated each step and gives the largest lattice index
   * to be evolved at each step given that information cannot travel faster
   * than the speed of light.
   * Set to be the mainimum of p.L and int(ceil((5.*R_scaled+t+p.dt)/p.dx))
   * if INFOMAX is defined - otherwise just p.L
   */
  int info_max;

} hydro_params;

/** Struct containing the fields defined on the lattice that we track
 * at every timestep.
 *
 * Scalar field fields:
 *
 * `phi`, `phi_old`, `pi`, `pi_future`.
 *
 * Fluid fields:
 *
 * `T`, `E`, `W`, `kappa`, `p`, `V`, and `Z`.
 *
 *
 */
typedef struct {
  // Scalar field

  /** `phi` is the scalar field on the current timestep.
   */
  double *phi;

  /** `pi` is the conjugate momenta of the scalar field.
   */
  double *pi;

  /** `pi_future` is the value of `pi` on the same timestep as `phi`.
   */
  double *pi_future;

  /** `phi_old` is the scalar field on the last timestep.
   */
  double *phiold;

  /** Array of values of radial direction at the boundaries of the grid.
   */
  double *xe;

  /** Array of values of radial direction at the centre of zones of the grid.
   */
  double *xc;

  // Fluid

  /** `T` is the temperature of the fluid.
   */
  double *T;

  /** `kappa` is the adiabatic index for the system.
   */
  double *kappa;

  /** `p` is the pressure of the fluid. Obtained by eq_of_state() and
   * used in hydro.
   */
  double *p;

  /** `E` is the internal energy density of the fluid.
   */
  double *E;

  /** `Z` is the fluid momentum density.
   */
  double *Z;

  /** `v` is the fluid 3-velocity, which always points radially.
   */
  double *v;

  /** `W` is the zone-centred boost.
   */
  double *W;
} hydro_fields;

// Declaration for random number generator.

extern const gsl_rng_type *Type;
extern gsl_rng *r;

// alloc.c

void alloc_fields(hydro_fields *f, hydro_params p);
void zero_fields(hydro_fields f, hydro_params p);
void free_fields(hydro_fields *f);

// evolve.c

void evolve_backstep(hydro_fields f, hydro_params p);
void evolve_field(hydro_fields f, hydro_params p);
void evolve_hydro(hydro_fields f, hydro_params p);
void evolve_hydro_classic(hydro_fields f, hydro_params p);


// potential.c

double Vf(hydro_params p, double T, double this_phi);
double Vdf(hydro_params p, double T, double this_phi);
double VTf(hydro_params p, double T, double this_phi);
double VTTf(hydro_params p, double T, double this_phi);
void Vpot(hydro_params p, double *T, double *phi, double *Vprecalc);
void Vdpot(hydro_params p, double *T, double *phi, double *Vprecalc);

// energy.c

double total_energy(hydro_fields f, hydro_params p);
double gradient_energy(hydro_fields f, hydro_params p);
double kinetic_energy(hydro_fields f, hydro_params p);
double rest_energy(hydro_fields f, hydro_params p);

void dump_energy(hydro_fields f, hydro_params p);

// eos.c

void find_Ta(hydro_fields f, hydro_params p);
void eq_of_state(hydro_fields f, hydro_params p);

// transport.c

void donor_E(hydro_fields f, hydro_params p);
void donor_Z(hydro_fields f, hydro_params p);
void van_leer_E(hydro_fields f, hydro_params p);
void van_leer_Z(hydro_fields f, hydro_params p);

// initial.c

void create_1D_bubble(hydro_fields f, hydro_params p);
double psibar(double x, double lbar);
void create_gaussian_bubble(hydro_fields f, hydro_params p);
void create_fluid_blob(hydro_fields f, hydro_params p);
void create_riemann(hydro_fields f, hydro_params p);

// output.c

double wallpos(hydro_fields f, hydro_params p);
double get_gamma_max(hydro_fields f, hydro_params p);
double get_s_max(hydro_fields f, hydro_params p);
double get_T_min(hydro_fields f, hydro_params p);

// parameters.c

hydro_params get_parameters(char *infile);

// comms.c
void halo_field(double *field, hydro_params p);
void halo_all_fields(hydro_fields f, hydro_params p);
