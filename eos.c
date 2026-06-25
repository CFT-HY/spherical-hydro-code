/** @file eos.c
 *
 * Calculations of the equation of state and T.
 *
 * Note that find_Ta() can be called seperately from eq_of_state() but
 * eq_of_state() at the start.
 *
 * We find `f.T` by solving
 * \f[
 * \epsilon = 3 a T^4 + V(\phi, T) - T \frac{\partial V}{\partial T}
 * \f]
 * for \f$ T \f$.
 *
 * This leads to
 * \f[
 * T^2= \dfrac{ \frac{1}{2} \gamma \phi^2
 *              \pm \sqrt{\frac{1}{4} \gamma^2\phi^4 +12a(\epsilon +
 *		    \frac{1}{2}\gamma T_0^2 \phi^2
 *                   -\frac{1}{4}\lambda\phi^4 + V_0)}}
 *	{6a}\text.
 * \f]
 *
 * Then `f.p` is found from
 * \f[
 * P = a T^4 + V(\phi, T)\text.
 * \f]
 *
 * The adiabatic constant `f.kappa` is given by
 * \f[
 * \kappa= 1 + \frac{PW}{E}\text.
 * \f]
 *
 * Alternatively in the BAG model we find `f.T` by solving
 * \f[
 * \epsilon = 3 a(\phi) T^4 + V_B(\phi)
 * \f]
 * and so
 * \f[
 *    T=\left( \dfrac{ \epsilon - V_B(\phi)}{3 a(\phi)}\right)^{1/4}
 * \f]
 * Then the pressure `f.p` is found from
 * \f[
 * P = a(\phi) T^4 - V_B(\phi)
 * \f]
 */
#include "hydro.h"

/** Find temperature by 'solving' equation of state.
 *
 * Root finding algorithm from internal energy equation.
 * Note that if `Tfix` goes negative then at that site `f.T` will become
 * NaN's which then spread.
 *
 * Directly copied from the 1+1 fortran code.
 */
void find_Ta(hydro_fields f, hydro_params p) {

  int x;

  double Tfix;

  for (x = 1; x <= p.info_max; x++) {
#ifdef BAG
    // Second term in power is just the potential,
    // should we just create an array here?
    Tfix =
        (f.E[x] / f.W[x] -
         (0.5 * p.gamma * f.phi[x] * f.phi[x] -
          p.alpha * f.phi[x] * f.phi[x] * f.phi[x] / 3.0 +
          0.25 * p.lambda * f.phi[x] * f.phi[x] * f.phi[x] * f.phi[x] - p.V0)) /
        (3. *
         (p.gdeg - p.V0 * f.phi[x] * f.phi[x] * (2 * f.phi[x] / p.phi_0 - 3.) /
                       (p.phi_0 * p.phi_0)));
    if (Tfix < 0) {
      fprintf(stderr,
              "Tfix -ve at (%d) \n"
              "Tfix = %f \n W = %f \n phi = %f \n E=%f \n",
              x, Tfix, f.W[x], f.phi[x], f.E[x]);
      exit(1);
    }

    f.T[x] = pow(Tfix, 0.25);
#else
    /*
     * NaN's happen when Tfix goes negative,
     * they then spread out from here.
     */
    Tfix =
        0.25 * p.gamma * p.gamma * f.phi[x] * f.phi[x] * f.phi[x] * f.phi[x] -
        12.0 * p.gdeg *
            (0.25 * p.lambda * f.phi[x] * f.phi[x] * f.phi[x] * f.phi[x] -
             p.V0 - 0.5 * p.gamma * p.T0 * p.T0 * f.phi[x] * f.phi[x] -
             f.E[x] / f.W[x]);

    //    if(Tfix < 0)
    //      Tfix = 0.0;

    f.T[x] = sqrt(1.0 / 6.0 / p.gdeg *
                  (0.5 * p.gamma * f.phi[x] * f.phi[x] + sqrt(Tfix)));
#endif // BAG
  }

  halo_field(f.T, p);
}

/** By 'solving' the equation of state, determine first T and then
 * pressure p and the adiabatic parameter kappa.
 *
 * Calls find_Ta() to obtain the temperature.
 */
void eq_of_state(hydro_fields f, hydro_params p) {

  int x;

  /*
   * Getting some space on the heap takes time -- but then, not sure
   * Vpot call is most efficient either (cannot fuse loops between find_Ta,
   * Vpot and this function. Will get rid of both simultaneously.
   */
  double *Vnew = (double *)malloc((p.L + 2) * sizeof(double));

  double tolE = 1e-3;

  find_Ta(f, p);

  Vpot(p, f.T, f.phi, Vnew);

  for (x = 1; x <= p.info_max; x++) {

    if (f.E[x] <
        tolE * f.W[x] * 3.0 * p.gdeg * f.T[x] * f.T[x] * f.T[x] * f.T[x]) {
      fprintf(stderr, "E getting dangerously small due to -ve V cont.\n");
      exit(100);
    }

    f.p[x] = p.gdeg * f.T[x] * f.T[x] * f.T[x] * f.T[x] - Vnew[x];
    f.kappa[x] = 1.0 + f.W[x] * f.p[x] / f.E[x];
  }

  halo_field(f.p, p);
  halo_field(f.kappa, p);

  free(Vnew);
}
