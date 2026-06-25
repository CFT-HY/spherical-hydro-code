/** @file evolve.c
 *
 * Everything to do with evolving fields and fluids with the
 * equations of motion.
 */
#include "hydro.h"

/** Infer conjugate momentum half a timestep previously to scalar field on
 * current timestep (necessary for leapfrog).
 *
 * Straight from fortran.
 */
void evolve_backstep(hydro_fields f, hydro_params p) {

  int x;

  for (x = 1; x <= p.L; x++)
    f.pi[x] =
        f.pi_future[x] -
        0.5 * p.dt / (SURF_FAC(f.xc[x]) * p.dx * p.dx) *
            (SURF_FAC(f.xe[x]) * (f.phi[x + 1] - f.phi[x]) -
             SURF_FAC(f.xe[x - 1]) * (f.phi[x] - f.phi[x - 1])) +
        0.125 * (p.dt / p.dx) * (p.dt / p.dx) / SURF_FAC(f.xc[x]) *
            (SURF_FAC(f.xe[x]) * (f.pi_future[x + 1] - f.pi_future[x]) -
             SURF_FAC(f.xe[x - 1]) * (f.pi_future[x] - f.pi_future[x - 1])) +
        0.5 * p.dt * Vdf(p, f.T[x], f.phi[x] - 0.25 * p.dt * f.pi_future[x]);

  halo_field(f.pi, p);
}

/** Evolve the scalar field forward one timestep.
 *
 * Uses leapfrog and Crank-Nicolson method to perform the update.
 *
 * Straight from fortran, except set v = 0 explicitly rather than in wrap
 */
void evolve_field(hydro_fields f, hydro_params p) {

  // Slow and not strictly necessary, see comments in eos.c
  double *Vdold = (double *)malloc((p.L + 2) * sizeof(double));

  int x;

  double piold, s;

  double Omega, rho;

  Vdpot(p, f.T, f.phi, Vdold);

  // Move conjugate momentum (leapfrog)
  for (x = 1; x <= p.info_max; x++) {
    piold = f.pi[x];

#ifndef PERIODIC_BC
    if (x==1) {
	Omega = 0;
	rho = 0;
    } else {
	Omega = p.noise*2*f.T[x]*p.C/((SURF_FAC(f.xc[x]))*p.dx*p.dt);
	rho = gsl_ran_gaussian(r, sqrt(Omega));
    }
#else
    Omega = p.noise*2*f.T[x]*p.C/((SURF_FAC(f.xc[x]))*p.dx*p.dt);
    rho = gsl_ran_gaussian(r, sqrt(Omega));
#endif

//    rho = gsl_ran_gaussian(r, sqrt(Omega));

    if (x==1) {fprintf(stderr, "Omega = %g, rho=%g\n", Omega, rho);}

    // first-order viscosity term
#ifdef DIMENSIONLESS
    s = -0.5 * p.dt * (p.C * f.phi[x] * f.phi[x] / f.T[x]) * f.W[x];
#else
    s = -0.5 * p.dt * p.C * f.W[x];
#endif

#ifdef DIMENSIONLESS
    // Evolve momentum, badly
    f.pi[x] = ((1 + s) * f.pi[x] +
               p.dt * ((SURF_FAC(f.xe[x]) * (f.phi[x + 1] - f.phi[x]) -
                        SURF_FAC(f.xe[x - 1]) * (f.phi[x] - f.phi[x - 1])) /
                           (SURF_FAC(f.xc[x]) * p.dx * p.dx) -
                       Vdold[x] - rho -
                       0.5 * (p.C * f.phi[x] * f.phi[x] / f.T[x]) * f.W[x] *
                           (f.v[x - 1] * (f.phi[x] - f.phi[x - 1]) +
                            f.v[x] * (f.phi[x + 1] - f.phi[x])) /
                           p.dx)) /
              (1 - s);
#else
    // solving EOM, Jacobians etc in place
    // Evolve momentum, badly
    f.pi[x] =
        +((1 + s) * f.pi[x] +
          p.dt * ((SURF_FAC(f.xe[x]) * (f.phi[x + 1] - f.phi[x]) -
                   SURF_FAC(f.xe[x - 1]) * (f.phi[x] - f.phi[x - 1])) /
                      (SURF_FAC(f.xc[x]) * p.dx * p.dx) -
                  Vdold[x] - rho -
                  0.5 * p.C * f.W[x] *
                      (f.v[x - 1] * (f.phi[x] - f.phi[x - 1]) +
                       f.v[x] * (f.phi[x + 1] - f.phi[x])) /
                      p.dx)) /
        (1 - s);
#endif

    /******************* ALTERNATIVELY: ******************
     // first order term
    f.pi[x] = (1+s)*f.pi[x]/(1-s);

#ifdef DIMENSIONLESS
// gradient term
    f.pi[x] = f.pi[x] -
0.5*p.dt*(p.C*f.phi[x]*f.phi[x]/f.T[x])*f.W[x]*(f.v[nb[x][1]]*(f.phi[x]-f.phi[nb[x][1]])
                                              + f.v[x]*(f.phi[nb[x][0]] -
f.phi[x]))/p.dx; #else
// gradient term
    f.pi[x] = f.pi[x] -
0.5*p.dt*p.C*f.W[x]*(f.v[nb[x][1]]*(f.phi[x]-f.phi[nb[x][1]])
                                              + f.v[x]*(f.phi[nb[x][0]] -
f.phi[x]))/p.dx; #endif

// splitting like this *seems* to conserve energy better than the original
scheme above

// vanilla scalar field gradient and potential terms but notice funky centred
derivative f.pi[x] = f.pi[x] + p.dt*((f.xe[x]*f.xe[x]*(f.phi[nb[x][0]]
                                                - f.phi[x])
                          - f.xe[nb[x][1]]*f.xe[nb[x][1]]*(f.phi[x]
                                                           - f.phi[nb[x][1]]))
                         /(f.xc[x]*f.xc[x]*p.dx*p.dx)
                        - Vdold[x]);
    *******************************************************/

    /* In the leapfrog/Verlet method, pi lives half a timestep behind
     * phi. Evolving by an additional half-interval between the new and
     * old pi's gives an approximation to the value of pi on the same
     * timestep as phi. This is useful for outputting energies, etc., but
     * is not used in the evolution code.
     */

    f.pi_future[x] = piold + 1.5 * (f.pi[x] - piold);
  }

  halo_field(f.pi, p);
  halo_field(f.pi_future, p);

  // Move field (leapfrog)
  for (x = 1; x <= p.info_max; x++) {
    f.phiold[x] = f.phi[x];
    f.phi[x] = f.phi[x] + p.dt * f.pi[x];
  }

  halo_field(f.phiold, p);
  halo_field(f.phi, p);

  free(Vdold);
}

/** Evolve the hydro forward one step except for transport.
 *
 * This follows chapters 2 and 3 in Wilson and Mathews, though in a different
 * order.
 * Update is performed in the following order within the function:
 * -# Update \f$ E\f$ and \f$ Z \f$ with Field-fluid interaction terms
 *    (potential and dissapitve term)
 * -# Update \f$ Z \f$ with pressure acceleration
 * -# Update covariant 4 velocity spatial terms \f$ U_i \f$.
 * -# Update contravariant 3 velocity \f$ V^i \f$.
 * -# Update Lorentz factor \f$ W \f$.
 * -# Update \f$ E \f$ with PdV work terms.
 *
 * Grid velocity is 0, lapse vector 0 and flat space.
 *
 * Basically straight from fortran. Original comment:
 *
 *   --  Does hydro except transport.  E  and  Z evolved.  v  and W
 *       obtained.  Uses artificial viscosity  Q,  adjusted with  Cav.
 *
 *   --  The order chosen is not unique, but is what I used in
 *       dissertation.  Should experiment with different orders,
 *       especially with position of field-fluid interaction,
 *       now placed first (otherwise order is from CW).
 *
 */

void evolve_hydro(hydro_fields f, hydro_params p) {

  int x;

  double *Vdmid = (double *)malloc((p.L + 2) * sizeof(double));
  double *Wold = (double *)malloc((p.L + 2) * sizeof(double));

  double *phiav = (double *)malloc((p.L + 2) * sizeof(double));
  double *dxphi = (double *)malloc((p.L + 2) * sizeof(double));
  double *phimid = (double *)malloc((p.L + 2) * sizeof(double));

  double *Wv = (double *)malloc((p.L + 2) * sizeof(double));
  double *Wa = (double *)malloc((p.L + 2) * sizeof(double));

  double *Q = (double *)malloc((p.L + 2) * sizeof(double));

  double gpi, dv, U, inner, s, Um;

  // phi lives inside zones, Z lives on zone boundaries
  // phi is half a timestep ahead of Z (being zonal)
  // therefore the phi that Z sees is phiav, and the gradient of phi is dxphi
  for (x = 1; x <= p.info_max; x++) {
    dxphi[x] =
        0.5 * (f.phiold[x + 1] + f.phi[x + 1] - f.phiold[x] - f.phi[x]) / p.dx;
    phiav[x] = 0.5 * (f.phiold[x] + f.phi[x]);
    phimid[x] =
        0.25 * (f.phiold[x + 1] + f.phi[x + 1] + f.phiold[x] + f.phi[x]);
  }

  halo_field(dxphi, p);
  halo_field(phiav, p);
  halo_field(phimid, p);

  // Reflective BC's wrap
#ifndef PERIODIC_BC
  dxphi[0] = 0.0;
#endif

  // Precompute potential on TIMESLICE
  Vdpot(p, f.T, phiav, Vdmid);

  // Field-fluid interaction and artificial viscosity for 'E'
  for (x = 1; x <= p.info_max; x++) {

#ifdef DIMENSIONLESS
    // evolve Z (eq 10 of 9512202)
    f.Z[x] = f.Z[x] -
             p.dt * 0.5 *
                 ((p.C * phimid[x] * phimid[x] / f.T[x]) *
                      (f.W[x] + f.W[x + 1]) // eta times boundary centred gamma
                      * (0.5 * (f.pi[x] + f.pi[x + 1]) +
                         f.v[x] * dxphi[x]) // boundary centred pi, v*grad(phi)
                  + (Vdmid[x] + Vdmid[x + 1])) *
                 dxphi[x];
    //  SPAT'Y recentred potential times grad(phi)
#else
    // evolve Z (eq 10 of 9512202)
    f.Z[x] =
        f.Z[x] -
        p.dt * 0.5 *
            (p.C * (f.W[x] + f.W[x + 1]) // eta times boundary centred gamma
                 * (0.5 * (f.pi[x] + f.pi[x + 1]) +
                    f.v[x] * dxphi[x]) // boundary centred pi, v*grad(phi)
             + (Vdmid[x] + Vdmid[x + 1])) *
            dxphi[x];
    //  SPAT'Y recentred potential times grad(phi)
#endif

    // zone centred gamma times (already zone centred) pi
    // plus v*grad(phi) which is all zone centred
    gpi = f.W[x] *
          (f.pi[x] + 0.5 * (f.v[x - 1] * dxphi[x - 1] + f.v[x] * dxphi[x]));
    // in above, could change nb[x][1] to nb[x][0] from fortran
    // for both v and dxphi

#ifdef DIMENSIONLESS
    // evolve E (eq 9 of 9512202)
    f.E[x] = f.E[x] + p.dt * ((p.C * phiav[x] * phiav[x] / f.T[x]) * gpi * gpi +
                              gpi * Vdmid[x]);
    // first term is coupling to scalar field, second is potential
#else
    // evolve E (eq 9 of 9512202)
    f.E[x] = f.E[x] + p.dt * (p.C * gpi * gpi + gpi * Vdmid[x]);
    // first term is coupling to scalar field, second is potential
#endif

    dv = f.v[x] - f.v[x - 1];

    // D term deleted in the following four lines
    if (dv < 0)
      Q[x] = p.Cav * f.E[x] * dv * dv;
    else
      Q[x] = 0.0;

    // Artificial viscosity term
    f.E[x] = f.E[x] - p.dt * Q[x] * f.W[x] * dv / p.dx;
  }

  halo_field(f.Z, p);
  halo_field(f.E, p);
  halo_field(Q, p);

  // previous site's 4-velocity, Z and v are zero at the origin anyway
  Um = 0.0;

  // Pressure acceleration (and artificial viscosity for 'Z')
  // W&M sec 2.4.12
  for (x = 1; x <= p.info_max; x++) {

    // Q term related to artificial viscosity; otherwise W&M eq (2.103)
    f.Z[x] = f.Z[x] - p.dt * (f.p[x + 1] - f.p[x] + Q[x + 1] - Q[x]) / p.dx;

    // update velocity v; denominator is W&M eq (2.85)
    // but note grid is Eulerian and D=0
    // then U is the four-velocity (2.84)
    // (what we call kappa they call sigma, ish?)
    // The Fortran code contained a centering error which has been fixed here.
    U = 2.0 * f.Z[x] / (f.kappa[x] * f.E[x] + f.kappa[x + 1] * f.E[x + 1]);

    Wa[x] = sqrt(1.0 + U * U);

    // three velocity, on zone edges like above U
    f.v[x] = U / Wa[x];

    Wold[x] = f.W[x];

  }

  // Boundary conditions require this, if we don't do "wrap"
#ifndef PERIODIC_BC
  f.Z[1] = 0.0;
  f.v[1] = 0.0;
#endif

  halo_field(f.Z, p);
  halo_field(f.v, p);
  halo_field(Wold, p);
  halo_field(Wa, p);



  // This has to be a separate loop since W is body-centred, and the zone edge values of Wa and v need to be haloed.
  for (x = 1; x <= p.info_max; x++) {

    // body-centred gamma factor, W&M eq 2.88.
    f.W[x] = sqrt(1 + 0.5 * (Wa[x]*f.v[x] *Wa[x]*f.v[x] + Wa[x-1]*f.v[x-1] *Wa[x-1]*f.v[x-1]));

  }


  halo_field(f.W, p);

  // Original comment: "Obtain boost factor W and pressure work on boost"
  for (x = 1; x <= p.info_max; x++) {
    // Wold[x] = f.W[x];

    // Calculate new zone-centred boost factor
    // this is just a repeat of what we did above...
    // inner = (0.5 * (f.Z[x - 1] + f.Z[x])) / (f.kappa[x] * f.E[x]);

    // inner*inner should equal U^2 + U[nb[x][1]]^2
    // to give the zone centred gamma factor
    // instead this uses the arithmetic mean (cf W&M eq 2.88)
    // f.W[x] = sqrt(1.0 + inner * inner);

    // This is W&M eq (2.89), 'cheap' way of doing the power
    // s = (f.kappa[x] - 1) * (f.W[x] - Wold[x]) / (f.W[x] + Wold[x]);
    // sort of E*exp(-2.0*s)
    // f.E[x] = f.E[x] * (1 - s) / (1 + s);
    // Do it properly nowadays, the performance penalty is around 10%:
    f.E[x] = f.E[x] * pow(Wold[x] / f.W[x], f.kappa[x] - 1);
  }

  // halo_field(f.W, p);
  halo_field(f.E, p);

  for (x = 1; x <= p.info_max; x++) {

    // Pressure work on divergence
    // Original comment: "Like CW, use time-averaged  W,  but new  v."

    // Velocity times area (boundary coord squared)
    // times (approximate?) body-centred gamma
    // Wv[x] = f.v[x] * SURF_FAC(f.xe[x]) * (f.W[x] + f.W[x + 1]) / 2.0;
    // this is W*V, we calculate

    // previously (why Wold is here, no idea):
    // Wv[x] = f.v[x] * SURF_FAC(f.xe[x] *(Wold[x] + f.W[x] + Wold[x+1] +
    // f.W[x+1])/4.0;

    // Purpose of this loop has changed, now we do W&M eq. 2.91, with a minus
    // sign inside the exponential (missing in 2.91). See also section 3.4.6
    // (with $V^g=0$), note the sign error in the exponential for E at the end
    // of the pseudocode and also W&M equation Eq. 3.45, second term, the W
    // part.
    s = 0.5 * (f.v[x] + f.v[x - 1]) * (Wa[x] - Wa[x - 1]) / p.dx;
    s = s * (f.kappa[x] - 1.0) * p.dt / (f.W[x]);
    f.E[x] = f.E[x] * exp(-s);
  }

  // Reflective BC's wrap
  // ifndef introduced in Cartesean coordinates but could've been left out
  // since Wv is no longer used
//#ifndef PERIODIC_BC
  //  Wv[0] = 0.0;
//#endif

  //  halo_field(Wv, p);

  halo_field(f.E, p);

  for (x = 1; x <= p.info_max; x++) {

    // (grad w)/dx
    // W&M (2.92) and (2.93) combined: divergence
    // s = (Wv[x] - Wv[x - 1]) / p.dx;
    // divide by zone volume times zone centred boost (previously W[x] +
    // Wold[x], not sure why)
    // s = s / (SURF_FAC(f.xc[x]));

    // by this stage s should have contributions from inside (2.91) and (2.93)
    // here we do the kappa multiplication and divide by 2 in preparation for
    // the 'cheap' exponential we also divide by the common zone centred
    // gamma factor
    // s = s * (f.kappa[x] - 1.0) * p.dt / (2.0 * f.W[x]);

    // smells like W&M eq (2.93)
    // similar to E*exp(-2.0*s);
    // f.E[x] = f.E[x] * (1 - s) / (1 + s);

    // Purpose of this loop has changed, now we do W&M equation 2.93. Wa is
    // boundary-centred gamma. There is an overall - sign inside the exponential
    // (missing in 2.93). See also W&M equation 3.55 and end of section 3.4.4
    // (but $\gamma=1$, $V^g=0$, and need spherical polar volume/area factors).
    //
    // s = (SURF_FAC(f.xe[x])*f.v[x]*Wa[x] -
    // SURF_FAC(f.xe[x-1])*f.v[x-1]*Wa[x-1])/(SURF_FAC(f.xc[x])*p.dx); s =
    // s*(f.kappa[x] - 1.0)*p.dt/f.W[x];
    s = (SURF_FAC(f.xe[x]) * f.v[x] - SURF_FAC(f.xe[x - 1]) * f.v[x - 1]) /
        (SURF_FAC(f.xc[x]) * p.dx);
    s = s * (f.kappa[x] - 1.0) * p.dt/f.W[x];
    f.E[x] = f.E[x] * exp(-s);
  }

  halo_field(f.E, p);

  // Clean up memory. Surely we don't need all these temporary arrays?
  free(Vdmid);
  free(Wold);
  free(phiav);
  free(dxphi);
  free(phimid);
  free(Wv);
  free(Wa);
  free(Q);
}


// 'old' version of evolve_hydro() for regression testing and posterity
void evolve_hydro_classic(hydro_fields f, hydro_params p) {

  int x;

  double *Vdmid = (double *)malloc((p.L+2) * sizeof(double));
  double *Wold = (double *)malloc((p.L+2) * sizeof(double));

  double *phiav = (double *)malloc((p.L+2) * sizeof(double));
  double *dxphi = (double *)malloc((p.L+2) * sizeof(double));
  double *phimid = (double *)malloc((p.L+2) * sizeof(double));

  double *Wv = (double *)malloc((p.L+2) * sizeof(double));

  double *Q = (double *)malloc((p.L+2) * sizeof(double));

  double gpi, dv, U, inner, s;

  // phi lives inside zones, Z lives on zone boundaries
  // phi is half a timestep ahead of Z (being zonal)
  // therefore the phi that Z sees is phiav, and the gradient of phi is dxphi
  for (x = 1; x <= p.info_max; x++) {
    dxphi[x] =
        0.5 * (f.phiold[x + 1] + f.phi[x + 1] - f.phiold[x] - f.phi[x]) / p.dx;
    phiav[x] = 0.5 * (f.phiold[x] + f.phi[x]);
    phimid[x] =
        0.25 * (f.phiold[x + 1] + f.phi[x + 1] + f.phiold[x] + f.phi[x]);
  }

  // Reflective BC's wrap
#ifndef PERIODIC_BC
  dxphi[1] = 0.0;
#endif

  halo_field(dxphi, p);
  halo_field(phiav, p);
  halo_field(phimid, p);

  // Precompute potential on TIMESLICE
  Vdpot(p, f.T, phiav, Vdmid);

  halo_field(Vdmid, p);

  // Field-fluid interaction and artificial viscosity for 'E'
  for (x = 1; x <= p.info_max; x++) {

#ifdef DIMENSIONLESS
    // evolve Z (eq 10 of 9512202)
    f.Z[x] = f.Z[x] -
             p.dt * 0.5 *
                 ((p.C * phimid[x] * phimid[x] / f.T[x]) *
                      (f.W[x] + f.W[x + 1]) // eta times boundary centred gamma
                      * (0.5 * (f.pi[x] + f.pi[x + 1]) +
                         f.v[x] * dxphi[x]) // boundary centred pi, v*grad(phi)
                  + (Vdmid[x] + Vdmid[x + 1])) *
                 dxphi[x];
    //  SPAT'Y recentred potential times grad(phi)
#else
    // evolve Z (eq 10 of 9512202)
    f.Z[x] =
        f.Z[x] -
        p.dt * 0.5 *
            (p.C * (f.W[x] + f.W[x + 1]) // eta times boundary centred gamma
                 * (0.5 * (f.pi[x] + f.pi[x + 1]) +
                    f.v[x] * dxphi[x]) // boundary centred pi, v*grad(phi)
             + (Vdmid[x] + Vdmid[x + 1])) *
            dxphi[x];
    //  SPAT'Y recentred potential times grad(phi)
#endif

    // zone centred gamma times (already zone centred) pi
    // plus v*grad(phi) which is all zone centred
    gpi = f.W[x] *
          (f.pi[x] + 0.5 * (f.v[x - 1] * dxphi[x - 1] + f.v[x] * dxphi[x]));
    // in above, could change x-1 to x+1 from fortran
    // for both v and dxphi

#ifdef DIMENSIONLESS
    // evolve E (eq 9 of 9512202)
    f.E[x] = f.E[x] + p.dt * ((p.C * phiav[x] * phiav[x] / f.T[x]) * gpi * gpi +
                              gpi * Vdmid[x]);
    // first term is coupling to scalar field, second is potential
#else
    // evolve E (eq 9 of 9512202)
    f.E[x] = f.E[x] + p.dt * (p.C * gpi * gpi + gpi * Vdmid[x]);
    // first term is coupling to scalar field, second is potential
#endif

    dv = f.v[x] - f.v[x - 1];

    // D term deleted in the following four lines
    if (dv < 0)
      Q[x] = p.Cav * f.E[x] * dv * dv;
    else
      Q[x] = 0.0;

    // Artificial viscosity term
    f.E[x] = f.E[x] - p.dt * Q[x] * f.W[x] * dv / p.dx;
  }

  halo_field(f.Z, p);
  halo_field(f.E, p);
  halo_field(Q, p);


  // Pressure acceleration (and artificial viscosity for 'Z')
  // W&M sec 2.4.12
  for (x = 1; x <= p.info_max; x++) {

    // Q term related to artificial viscosity; otherwise W&M eq (2.103)
    f.Z[x] = f.Z[x] - p.dt * (f.p[x + 1] - f.p[x] + Q[x + 1] - Q[x]) / p.dx;

    // update velocity v; denominator is W&M eq (2.85)
    // but note grid is Eulerian and D=0
    // then U is the four-velocity (2.84)
    // (what we call kappa they call sigma, ish?)
    // MBH 202301 - centering error?
    //    U = 2.0*f.Z[x] / (f.kappa[x]*(f.E[x] + f.E[x+1]) );
    U = 2.0 * f.Z[x] / (f.kappa[x] * f.E[x] + f.kappa[x + 1] * f.E[x + 1]);

    // three velocity
    f.v[x] = U / sqrt(1.0 + U * U);
  }

  // Boundary conditions require this, if we don't do "wrap"
#ifndef PERIODIC_BC
  f.Z[1] = 0.0;
  f.v[1] = 0.0;
#endif

  halo_field(f.Z, p);
  halo_field(f.v, p);

  // Original comment: "Obtain boost factor W and pressure work on boost"
  for (x = 1; x <= p.info_max; x++) {
    Wold[x] = f.W[x];

    // Calculate new zone-centred boost factor
    // this is just a repeat of what we did above...
    inner = (0.5 * (f.Z[x - 1] + f.Z[x])) / (f.kappa[x] * f.E[x]);

    // inner*inner should equal U^2 + U[x-1]^2
    // to give the zone centred gamma factor
    // instead this uses the arithmetic mean (cf W&M eq 2.88)
    f.W[x] = sqrt(1.0 + inner * inner);

    // This is W&M eq (2.89), poor man's way of doing the power
    s = (f.kappa[x] - 1) * (f.W[x] - Wold[x]) / (f.W[x] + Wold[x]);
    // sort of E*exp(-2.0*s)
    f.E[x] = f.E[x] * (1 - s) / (1 + s);
  }

  halo_field(f.W, p);
  halo_field(f.E, p);

  // Pressure work on divergence
  // Original comment: "Like CW, use time-averaged  W,  but new  v."
  for (x = 1; x <= p.info_max; x++) {

    // Velocity times area (boundary coord squared)
    // times poor man's volume gamma
    Wv[x] = f.v[x] * SURF_FAC(f.xe[x]) * (f.W[x] + f.W[x + 1]) / 2.0;
    // this is W*V, we calculate

    // previously (why Wold is here, no idea):
    //      *(Wold[x] + W[x] + W[x+1] + W[x+1])/4.0;
  }

  // Reflective BC's wrap
#ifndef PERIODIC_BC
  Wv[1] = 0.0;
#endif

  halo_field(Wv, p);

  // (grad w)/dx
  for (x = 1; x <= p.info_max; x++) {

    // W&M (2.92) and (2.93) combined: divergence
    s = (Wv[x] - Wv[x - 1]) / p.dx;
    // divide by zone volume times zone centred boost (previously W[x] +
    // Wold[x], not sure why)
    s = s / (SURF_FAC(f.xc[x]));

    // by this stage s should have contributions from inside (2.91) and (2.93)
    // here we do the kappa multiplication and divide by 2 in preparation for
    // the poor man's exponential we also divide by the common zone centred
    // gamma factor
    s = s * (f.kappa[x] - 1.0) * p.dt / (2.0 * f.W[x]);

    // smells like W&M eq (2.93)
    // similar to E*exp(-2.0*s);
    f.E[x] = f.E[x] * (1 - s) / (1 + s);
  }

  halo_field(f.E, p);

  // Clean up memory. Surely we don't need all these temporary arrays?
  free(Vdmid);
  free(Wold);
  free(phiav);
  free(dxphi);
  free(phimid);
  free(Wv);
  free(Q);
}