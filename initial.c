/** @file initial.c
 *
 * Initial conditions for hydro evolution.
 *
 *
 * Bubbles are generally nucleated as blobs of scalar field with the
 * Gaussian ansatz. The value of the field at the centre of the blob is
 * is the broken-phase value of the scalar field,
 * \f[
 *  \phi_\text{min} = \frac{\alpha T_N + \sqrt{(\alpha T_N)^2
 *                                      - 4 \lambda\gamma (T_N^2 - T_0^2)}}
 *                         {2\lambda}
 * \f]
 *
 * The surface tension is
 * \f[
 *  \sigma = \frac{2\sqrt{2}}{81} \frac{\alpha^3}{\lambda^{5/2}}
 * \f]
 *
 * In the BAG model
 * \f[
 * \phi_\text{min} = \frac{\alpha + \sqrt{\alpha^2
 *                                      - 4 \lambda\gamma}}
 *                         {2\lambda}
 * \f]
 * \f[
 *  \sigma=\frac{\left(\alpha \left(\alpha + \sqrt{\alpha^2 - 4 \gamma \lambda}
 *                                  \right) -2\gamma \lambda \right)^{3/2}}
 *              {24 \lambda^{5/2}}
 * \f]
 * The radius of the critical bubble is
 * \f[
 *  R_\text{crit} =  \frac{2 \sigma}{V(0,T_N)-V(\phi_b,T_N)}
 * \f]
 * This is scaled by `p.scale` to get the initial conditions for
 * a freshly-nucleated Gaussian blob. This scaling may be necessary
 * to get the bubbles to grow due to e.g. lattice artifacts.
 *
 *
 * These expressions are used in various functions in this file.
 *
 * `phimin` and `Rcritical` can be specified to be different values
 * in the parameters file.
 *
 */
#include "hydro.h"

/** Create critical spherical gaussian bubble.
 *
 * Straight from fortran.
 */
void create_gaussian_bubble(hydro_fields f, hydro_params p) {

  fprintf(stderr,
          "** Initial conditions magic:\n"
          "** sigmlo %g\n",
          p.surface_tension);

  fprintf(stderr, "** phimin %g, R_critical %g, R_scaled %g\n", p.phimin,
          p.R_critical, p.R_scaled);

  int x;

  for (x = 1; x <= p.L; x++) {
    // "Fish ladder:"
    // The edge of the coordinate; xxwall is set in
    // main.c to avoid problems in the origin
    f.xe[x] = -1.0 * p.xxwall + (x - 1 - 0.0) * p.dx;
    // The centre of the coordinate
    f.xc[x] = -1.0 * p.xxwall + (x - 1 - 0.5) * p.dx;

    f.phi[x] = p.phimin * exp(-1.0 * (f.xc[x] + p.xxwall + 0.5 * p.dx) *
                              (f.xc[x] + p.xxwall + 0.5 * p.dx) / 2.0 /
                              (p.R_scaled * p.R_scaled));

    f.pi_future[x] = 0.0;

    f.T[x] = p.Tconst;

    f.E[x] = 3.0 * p.gdeg * f.T[x] * f.T[x] * f.T[x] * f.T[x] +
             Vf(p, f.T[x], f.phi[x]) - f.T[x] * VTf(p, f.T[x], f.phi[x]);

    // For debugging purposes
    // fprintf(stderr,"xc = %lf fi = %lf E = %lf\n", xc[x], phi[x],E[x]);

    f.Z[x] = 0.0;
    f.v[x] = 0.0;

    f.W[x] = 1.0;
  }
}

/** Switches to a tanh-profile instead of gaussian.
 */

void create_tanh_bubble(hydro_fields f, hydro_params p) {

  fprintf(stderr,
          "** Initial conditions magic:\n"
          "** sigmlo %g\n",
          p.surface_tension);

  fprintf(stderr, "** phimin %g, R_critical %g, R_scaled %g\n", p.phimin,
          p.R_critical, p.R_scaled);

  int x;

  for (x = 1; x <= p.L; x++) {
    // The edge of the coordinate
    f.xe[x] = -1.0 * p.xxwall + (x - 1 - 0.0) * p.dx;
    // The centre of the coordinate
    f.xc[x] = -1.0 * p.xxwall + (x - 1 - 0.5) * p.dx;

    /** The shape of /f$ \phi /f$ is the only thing changed here.
     */
    f.phi[x] = p.phimin / 2 * (1 - tanh((f.xc[x] - p.R_critical) / (p.l_w)));

    f.pi_future[x] = 0.0;

    f.E[x] = 3.0 * p.gdeg * f.T[x] * f.T[x] * f.T[x] * f.T[x] +
             Vf(p, f.T[x], f.phi[x]) - f.T[x] * VTf(p, f.T[x], f.phi[x]);

    // For debugging purposes
    // fprintf(stderr,"xc = %lf fi = %lf E = %lf\n", xc[x], phi[x],E[x]);

    f.Z[x] = 0.0;
    f.v[x] = 0.0;

    f.W[x] = 1.0;
  }
}

/** Modifies the tanh-bubble to create a droplet of the symmetric phase.
 */

void create_tanh_droplet(hydro_fields f, hydro_params p) {

  fprintf(stderr,
          "** Initial conditions magic:\n"
          "** sigmlo %g\n",
          p.surface_tension);

  fprintf(stderr, "** phimin %g, R_critical %g, R_scaled %g\n", p.phimin,
          p.R_critical, p.R_scaled);

  int x;

  for (x = 1; x <= p.L; x++) {
    // The edge of the coordinate
    f.xe[x] = -1.0 * p.xxwall + (x - 1 - 0.0) * p.dx;
    // The centre of the coordinate
    f.xc[x] = -1.0 * p.xxwall + (x - 1 - 0.5) * p.dx;

    /** The sign and the argument of \f$ \tanh{} \f$ are the only things
     * changed in \f$ \phi \f$.
     */
    f.phi[x] = p.phimin / 2 * (1 + tanh((f.xc[x] - p.R_critical) / (p.l_w)));

    f.pi_future[x] = 0.0;

    f.T[x] = p.Tconst;

    f.E[x] = 3.0 * p.gdeg * f.T[x] * f.T[x] * f.T[x] * f.T[x] +
             Vf(p, f.T[x], f.phi[x]) - f.T[x] * VTf(p, f.T[x], f.phi[x]);

    // For debugging purposes
    // fprintf(stderr,"xc = %lf fi = %lf E = %lf\n", xc[x], phi[x],E[x]);

    f.Z[x] = 0.0;
    f.v[x] = 0.0;

    f.W[x] = 1.0;
  }
}

/** Create spherical gaussian blob of fluid energy density, but all of
 * phi in broken phase.
 */
void create_fluid_blob(hydro_fields f, hydro_params p) {

  double T_dev = 0.9 * (1. - p.Tconst);

  int x;

  for (x = 1; x <= p.L; x++) {
    f.xe[x] = -1.0 * p.xxwall + (x - 1 - 0.0) * p.dx;
    f.xc[x] = -1.0 * p.xxwall + (x - 1 - 0.5) * p.dx;

    // f.phi[x] = 0.0;
    f.phi[x] = p.phimin;

    f.pi_future[x] = 0.0;

    f.T[x] = p.Tconst + T_dev * exp(-0.25 * (f.xc[x] + p.xxwall + 0.5 * p.dx) *
                                    (f.xc[x] + p.xxwall + 0.5 * p.dx) / 2.0 /
                                    (p.R_scaled * p.R_scaled));

    f.E[x] = 3.0 * p.gdeg * f.T[x] * f.T[x] * f.T[x] * f.T[x] +
             Vf(p, f.T[x], f.phi[x]) - f.T[x] * VTf(p, f.T[x], f.phi[x]);

    // For debugging purposes
    // fprintf(stderr,"xc = %lf fi = %lf E = %lf\n", xc[x], phi[x],E[x]);

    f.Z[x] = 0.0;
    f.v[x] = 0.0;

    f.W[x] = 1.0;
  }
}
