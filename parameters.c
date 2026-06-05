/** @file parameters.c
 *
 * Load parameters from infile, in form "key value".
 */
#include "hydro.h"

/** Mostly boilerplate code for parsing lines of the form "key value"
 * from a file.
 *
 * This was previously done through call-by-reference, but the
 * parameters struct (defined in hydro.h) makes the calls a lot
 * neater, even if what is being read in is a little bit more opaque
 * here.
 *
 * For clarity, we try to keep the order in which variables are
 * initialised and parsed the same as for the struct. This helps keep
 * this messy repetitive code as tidy as possible.
 *
 * Note, empty lines and lines where the first non-space character is
 * '#' are not parsed.
 *
 * A significant outstanding issue is the limited line length due to
 * our naive use of fgets, but this is unlikely to cause trouble with
 * the sort of parameters we are using.
 */
hydro_params get_parameters(char *infile) {

  hydro_params p;

  int set_dx = 0;
  int set_dt = 0;

  int set_seed = 0;
  int set_noise = 0;

  int set_L = 0;
  int set_steps = 0;
  int set_timeseriesinterval = 0;
  int set_lineoutinterval = 0;

  int set_timeseriesfile = 0;
  int set_lineoutfile = 0;

  int set_Cav = 0;
  int set_C = 0;

  int set_phimin = 0;
  int set_R_critical = 0;
  int set_scale = 0;

  int set_alpha = 0;
  int set_gamma = 0;
  int set_lambda = 0;

  int set_gstar = 0;

  int set_T0 = 0;
  int set_Tconst = 0;

#ifdef RIEMANN
  int set_Tin = 0;
#endif

  float gstar_broken;
  float theta_broken;
  float theta_symmetric;
  float e_thermal_broken;
  float e_thermal_symmetric;
  float alpha_n;

  // these lengths should be more elegantly coded
  char key[100];
  char value[200];
  char total[300];

  int ret;
  char *retptr;

  FILE *fp;

  if (access(infile, R_OK) != 0) {
    fprintf(stderr, "Cannot read parameter file: %s\n", infile);
    exit(1);
  }

  fp = fopen(infile, "r");

  while (!feof(fp)) {

    // gets is dodgy, fgets less so
    retptr = fgets(total, 298, fp);

    // probably EOF
    if (retptr == NULL)
      continue;

    // Not handled gracefully
    if (index(total, '\n') == NULL) {
      fprintf(stderr, "Line too long!\n");
      continue;
    }

    ret = sscanf(total, "%99s%99s", key, value);

    // Not of the form "<key> <value>"
    // -- line is blank
    if (ret == EOF)
      continue;

    // Not of the form "<key> <value>"
    // -- other reason
    if (ret != 2) {
      // Get rid of the newline
      // -- doesn't leak memory, we're on the stack
      *(index(total, '\n')) = '\0';

      fprintf(stderr, "Unable to parse input line: \"%s\"\n", total);
      continue;
    }

    // Comment
    if (key[0] == '#') {
      continue;
    }

    // Check for parameters (in order)
    if (!strcasecmp(key, "dx")) {
      p.dx = strtod(value, NULL);
      set_dx = 1;
    } else if (!strcasecmp(key, "dt")) {
      p.dt = strtod(value, NULL);
      set_dt = 1;
    } else if (!strcasecmp(key, "seed")) {
      if(!strcasecmp(value,"time")) {
        p.seed = time(NULL);
      } else {
        p.seed = strtol(value,NULL,10);
      }
      set_seed = 1;
    } else if (!strcasecmp(key, "noise")) {
      p.noise = strtod(value, NULL);
      set_noise = 1;
    } else if (!strcasecmp(key, "L")) {
      p.L = strtol(value, NULL, 10);
      set_L = 1;
    } else if (!strcasecmp(key, "steps")) {
      p.steps = strtol(value, NULL, 10);
      set_steps = 1;
    } else if (!strcasecmp(key, "timeseriesinterval")) {
      p.timeseriesinterval = strtol(value, NULL, 10);
      set_timeseriesinterval = 1;
    } else if (!strcasecmp(key, "lineoutinterval")) {
      p.lineoutinterval = strtol(value, NULL, 10);
      set_lineoutinterval = 1;
    } else if (!strcasecmp(key, "timeseriesfile")) {
      strcpy(p.timeseriesfile, value);
      set_timeseriesfile = 1;
    } else if (!strcasecmp(key, "lineoutfile")) {
      strcpy(p.lineoutfile, value);
      set_lineoutfile = 1;
    } else if (!strcasecmp(key, "Cav")) {
      p.Cav = strtod(value, NULL);
      set_Cav = 1;
    } else if (!strcasecmp(key, "C")) {
      p.C = strtod(value, NULL);
      set_C = 1;
    } else if (!strcasecmp(key, "phimin")) {
      p.phimin = strtod(value, NULL);
      set_phimin = 1;
    } else if (!strcasecmp(key, "R_critical")) {
      p.R_critical = strtod(value, NULL);
      set_R_critical = 1;
    } else if (!strcasecmp(key, "scale")) {
      p.scale = strtod(value, NULL);
      set_scale = 1;
    } else if (!strcasecmp(key, "alpha")) {
      p.alpha = strtod(value, NULL);
      set_alpha = 1;
    } else if (!strcasecmp(key, "gamma")) {
      p.gamma = strtod(value, NULL);
      set_gamma = 1;
    } else if (!strcasecmp(key, "lambda")) {
      p.lambda = strtod(value, NULL);
      set_lambda = 1;
    } else if (!strcasecmp(key, "gstar")) {
      p.gstar = strtod(value, NULL);
      set_gstar = 1;
    } else if (!strcasecmp(key, "T0")) {
      p.T0 = strtod(value, NULL);
      set_T0 = 1;
    } else if (!strcasecmp(key, "Tconst")) {
      p.Tconst = strtod(value, NULL);
      set_Tconst = 1;
    }
#ifdef RIEMANN
    else if(!strcasecmp(key,"Tin")) {
      p.Tin = strtod(value,NULL);
      set_Tin = 1;
    }
#endif
  }

  // Check parameters were set (in order)
  if (!set_dx) {
    fprintf(stderr, "Did not set parameter \'dx\'\n");
    exit(100);
  } else if (!set_dt) {
    fprintf(stderr, "Did not set parameter \'dt\'\n");
    exit(100);
  } else if (!set_seed) {
    fprintf(stderr, "Did not set parameter \'seed\'\n");
    exit(100);
  } else if (!set_noise) {
    fprintf(stderr, "Did not set parameter \'noise\'\n");
    exit(100);
  } else if (!set_L) {
    fprintf(stderr, "Did not set parameter \'L\'\n");
    exit(100);
  } else if (!set_steps) {
    fprintf(stderr, "Did not set parameter \'steps\'\n");
    exit(100);
  } else if (!set_timeseriesinterval) {
    fprintf(stderr, "Did not set parameter \'timeseriesinterval\'\n");
    exit(100);
  } else if (!set_lineoutinterval) {
    fprintf(stderr, "Did not set parameter \'lineoutinterval\'\n");
    exit(100);
  } else if (!set_timeseriesfile) {
    fprintf(stderr, "Did not set parameter \'timeseriesfile\'\n");
    exit(100);
  } else if (!set_lineoutfile) {
    fprintf(stderr, "Did not set parameter \'lineoutfile\'\n");
    exit(100);
  } else if (!set_Cav) {
    fprintf(stderr, "Did not set parameter \'Cav\'\n");
    exit(100);
  } else if (!set_C) {
    fprintf(stderr, "Did not set parameter \'C\'\n");
    exit(100);
  } else if (!set_alpha) {
    fprintf(stderr, "Did not set parameter \'alpha\'\n");
    exit(100);
  } else if (!set_gamma) {
    fprintf(stderr, "Did not set parameter \'gamma\'\n");
    exit(100);
  } else if (!set_lambda) {
    fprintf(stderr, "Did not set parameter \'lambda\'\n");
    exit(100);
  } else if (!set_gstar) {
    fprintf(stderr, "Did not set parameter \'gstar\'\n");
    exit(100);
  } else if (!set_T0) {
    fprintf(stderr, "Did not set parameter \'T0\'\n");
    exit(100);
  } else if (!set_Tconst) {
    fprintf(stderr, "Did not set parameter \'Tconst\'\n");
    exit(100);
  } else if (!set_scale) {
    fprintf(stderr, "Did not set parameter \'scale\'\n");
    exit(100);
  }
#ifdef RIEMANN
  else if(!set_Tin) {
    fprintf(stderr, "Did not set parameter \'Tin\'\n");
    exit(100);
  }
#endif

#ifdef BAG

  p.phi_0 = (p.alpha + sqrt(p.alpha * p.alpha - 4. * p.gamma * p.lambda)) /
            (2. * p.lambda);

  p.V0 = (0.5 * p.gamma * p.phi_0 * p.phi_0 -
          p.alpha * p.phi_0 * p.phi_0 * p.phi_0 / 3. +
          0.25 * p.lambda * p.phi_0 * p.phi_0 * p.phi_0 * p.phi_0);

#else
  p.V0 = -0.25 * p.gamma * p.gamma * p.T0 * p.T0 * p.T0 * p.T0 / p.lambda;
#endif // BAG

  // Set bubble profile parameters:
#ifdef BAG
  p.surface_tension = (pow(p.alpha * (p.alpha + sqrt(p.alpha * p.alpha -
                                                     4. * p.gamma * p.lambda)) -
                               2 * p.gamma * p.lambda,
                           3 / 2.) /
                       (24. * p.lambda * p.lambda * sqrt(p.lambda)));
#else
  p.surface_tension =
      (p.alpha * p.alpha * p.alpha / (p.lambda * p.lambda * sqrt(p.lambda)) *
       (2.0 * sqrt(2.0) / 81.0));
#endif // BAG

  if (p.phimin <= 0. || !set_phimin) {
    fprintf(stderr, "phimin not set, defaulting to broken phase value. \n");
#ifdef BAG
    p.phimin = p.phi_0;
#else
    p.phimin =
        (p.alpha * p.Tconst +
         sqrt((p.alpha * p.Tconst) * (p.alpha * p.Tconst) -
              4.0 * p.lambda * p.gamma * (p.Tconst * p.Tconst - p.T0 * p.T0))) /
        (2.0 * p.lambda);
#endif // BAG
  }
  if (p.R_critical <= 0. || !set_R_critical) {
    fprintf(stderr, "R_critical not set, defaulting to gaussian ansatz. \n");
    p.R_critical = 2.0 * p.surface_tension /
                   (Vf(p, p.Tconst, 0.0) - Vf(p, p.Tconst, p.phimin));
  }
  p.R_scaled = p.scale * p.R_critical;

  // Was set in main
  p.gdeg = p.gstar*M_PI*M_PI/90.0;

  // Report what we found
  fprintf(stderr,
          "-- Read parameters from %s:\n"
          "-- dx %g, dt %g, L %d, steps %d,\n"
	  "-- noise %g,\n"
          "-- timeseriesinterval %d, lineoutinterval %d,\n"
          "-- timeseriesfile %s,\n"
          "-- lineoutfile %s,\n"
          "-- Cav %g, C %g,\n"
          "-- alpha %g, gamma %g, lambda %g\n"
          "-- T0 %g, Tconst %g, gstar %g\n",
          infile, p.dx, p.dt, p.L, p.steps, p.noise, p.timeseriesinterval,
          p.lineoutinterval, p.timeseriesfile, p.lineoutfile, p.Cav, p.C,
          p.alpha, p.gamma, p.lambda, p.T0, p.Tconst, p.gstar);

  fprintf(stderr, "-- Seed set to %d\n", p.seed);

  // Report thermodynamic parameters
  theta_symmetric = Vf(p, p.Tconst, 0) - 0.25*p.Tconst*VTf(p, p.Tconst, 0);
  theta_broken = Vf(p, p.Tconst, p.phimin) - 0.25*p.Tconst*VTf(p, p.Tconst, p.phimin);
  e_thermal_symmetric = 3.0*p.gdeg*p.Tconst*p.Tconst*p.Tconst*p.Tconst
              - 0.75*p.Tconst*VTf(p, p.Tconst, 0);
  e_thermal_broken = 3.0*p.gdeg*p.Tconst*p.Tconst*p.Tconst*p.Tconst
              - 0.75*p.Tconst*VTf(p, p.Tconst, p.phimin);
  alpha_n = (theta_symmetric - theta_broken)/e_thermal_symmetric;
  gstar_broken = e_thermal_broken/(M_PI*M_PI/30)/(p.Tconst*p.Tconst*p.Tconst*p.Tconst);
  fprintf(stderr,"-- Derived parameters:\n"
    "-- phimin %g, R_critical %g\n"
    "-- theta_symmetric %g, theta_broken %g\n"
    "-- thermal energy symmetric %g, thermal energy broken %g\n"
    "-- alpha_n %g, gstar_broken %g\n",
          p.phimin, p.R_critical,
          theta_symmetric, theta_broken,
          e_thermal_symmetric, e_thermal_broken,
          alpha_n, gstar_broken);

  return p;
}
