/* parameters.c
 *
 * Load parameters from stdin, in form "key value".
 */
#include "hydro.h"


/* hydro_params get_parameters()
 *
 * Mostly boilerplate code for parsing lines of the form "key value" 
 * from a file (currently stdin).
 *
 * I previously did this call-by-reference, but the parameters struct
 * (defined in hydro.h) makes the calls a lot neater, even if what is
 * being read in is a little bit more opaque here.
 *
 * For clarity, I try to keep the order in which variables are initialised
 * and parsed the same as for the struct. This helps keep this messy
 * repetitive code as tidy as possible.
 *
 * Note, empty lines and lines where the first non-space character is
 * '#' are not parsed.
 *
 * A significant outstanding issue is the limited line length due to our
 * naive use of fgets, but this is unlikely to cause trouble
 * with the sort of parameters we are using.
 */
hydro_params get_parameters(char *infile)
{

  hydro_params p;

  int set_dx = 0;
  int set_dt = 0;
 
  int set_N = 0;
  int set_steps = 0;
  int set_interval = 0;

  int set_k1 = 0;
  int set_k2 = 0;
  int set_k3 = 0;
  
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


  char key[100];
  char value[100];
  char total[200];

  int ret;
  char *retptr;

  FILE *fp;

  if(access(infile, R_OK) != 0) {
    fprintf(stderr, "Cannot read parameter file: %s\n", infile);
    exit(1);
  }

  fp = fopen(infile,"r");


  while(!feof(fp)) {

    // gets is dodgy, fgets less so
    retptr = fgets(total,198,fp);

    // probably EOF
    if(retptr == NULL)
      continue;

    // Not handled gracefully
    if(index(total,'\n') == NULL) {
      fprintf(stderr,"Line too long!\n");
      continue;
    }
    
    ret = sscanf(total,"%99s%99s",key,value);


    // Not of the form "<key> <value>"
    // -- line is blank
    if(ret == EOF)
      continue;

    // Not of the form "<key> <value>"
    // -- other reason
    if (ret != 2) {
      // Get rid of the newline
      // -- doesn't leak memory, we're on the stack
      *(index(total, '\n')) = '\0';

      fprintf(stderr,"Unable to parse input line: \"%s\"\n", total);
      continue;
    }
    
    // Comment
    if(key[0] == '#') {
      continue;
    }


    // Check for parameters (in order)
    if(!strcasecmp(key,"dx")) {
      p.dx = strtod(value,NULL);
      set_dx = 1;
    }
    else if(!strcasecmp(key,"dt")) {
      p.dt = strtod(value,NULL);
      set_dt = 1;
    }    
    else if(!strcasecmp(key,"N")) {
      p.N = strtol(value,NULL,10);
      set_N = 1;
    } 
    else if(!strcasecmp(key,"steps")) {
      p.steps = strtol(value,NULL,10);
      set_steps = 1;
    }
    else if(!strcasecmp(key,"interval")) {
      p.interval = strtol(value,NULL,10);
      set_interval = 1;
    }
    else if(!strcasecmp(key,"k1")) {
      p.k1 = strtod(value,NULL);
      set_k1 = 1;
    }
    else if(!strcasecmp(key,"k2")) {
      p.k2 = strtod(value,NULL);
      set_k2 = 1;
    }
    else if(!strcasecmp(key,"k3")) {
      p.k3 = strtod(value,NULL);
      set_k3 = 1;
    }
    else if(!strcasecmp(key,"C")) {
      p.C = strtod(value,NULL);
      set_C = 1;
    }
    else if(!strcasecmp(key,"phimin")) {
      p.phimin = strtod(value,NULL);
      set_phimin = 1;
    } 
    else if(!strcasecmp(key,"R_critical")) {
      p.R_critical = strtod(value,NULL);
      set_R_critical = 1;
    } 
    else if(!strcasecmp(key,"scale")) {
      p.scale = strtod(value,NULL);
      set_scale = 1;
    }
    else if(!strcasecmp(key,"alpha")) {
      p.alpha = strtod(value,NULL);
      set_alpha = 1;
    }
    else if(!strcasecmp(key,"gamma")) {
      p.gamma = strtod(value,NULL);
      set_gamma = 1;
    }
    else if(!strcasecmp(key,"lambda")) {
      p.lambda = strtod(value,NULL);
      set_lambda = 1;
    }
    else if(!strcasecmp(key,"gstar")) {
      p.gstar = strtod(value,NULL);
      set_gstar = 1;
    }
    else if(!strcasecmp(key,"T0")) {
      p.T0 = strtod(value,NULL);
      set_T0 = 1;
    }
    else if(!strcasecmp(key,"Tconst")) {
      p.Tconst = strtod(value,NULL);
      set_Tconst = 1;
    }

  }
  
  // Check parameters were set (in order)
  if(!set_dx) {
    fprintf(stderr, "Did not set parameter \'dx\'\n");
    exit(100);
  } else if(!set_dt) {
    fprintf(stderr, "Did not set parameter \'dt\'\n");
    exit(100);
  } else if(!set_N) {
    fprintf(stderr, "Did not set parameter \'N\'\n");
    exit(100);
  } else if(!set_steps) {
    fprintf(stderr, "Did not set parameter \'steps\'\n");
    exit(100);
  } else if(!set_interval) {
    fprintf(stderr, "Did not set parameter \'interval\'\n");
    exit(100);
  } else if(!set_k1) {
    fprintf(stderr, "Did not set parameter \'k1\'\n");
    exit(100);
  } else if(!set_k2) {
    fprintf(stderr, "Did not set parameter \'k2\'\n");
    exit(100);
  } else if(!set_k3) {
    fprintf(stderr, "Did not set parameter \'k3\'\n");
    exit(100);
  } else if(!set_C) {
    fprintf(stderr, "Did not set parameter \'C\'\n");
    exit(100);
  } else if(!set_alpha) {
    fprintf(stderr, "Did not set parameter \'alpha\'\n");
    exit(100);
  } else if(!set_gamma) {
    fprintf(stderr, "Did not set parameter \'gamma\'\n");
    exit(100);
  } else if(!set_lambda) {
    fprintf(stderr, "Did not set parameter \'lambda\'\n");
    exit(100);
  } else if(!set_gstar) {
    fprintf(stderr, "Did not set parameter \'gstar\'\n");
    exit(100);
  } else if(!set_T0) {
    fprintf(stderr, "Did not set parameter \'T0\'\n");
    exit(100);
  } else if(!set_Tconst) {
    fprintf(stderr, "Did not set parameter \'Tconst\'\n");
    exit(100);
  }

  
#ifdef BAG
  p.V0 = (1./(96.*p.lambda*p.lambda*p.lambda)
	 *(p.alpha + sqrt(p.alpha*p.alpha - 4.*p.gamma*p.lambda))
	 *(p.alpha + sqrt(p.alpha*p.alpha - 4.*p.gamma*p.lambda))
	 *(-6*p.gamma*p.lambda
	   + p.alpha*(p.alpha + sqrt(p.alpha*p.alpha - 4.*p.gamma*p.lambda))));
  
  p.phi_0 = (p.alpha + sqrt(p.alpha*p.alpha - 4.*p.gamma*p.lambda))/(2.*p.lambda);
#else
  p.V0 = 0.25*p.gamma*p.gamma*p.T0*p.T0*p.T0*p.T0/p.lambda;
#endif // BAG

  // Set bubble profile parameters:
#ifdef BAG
  p.surface_tension = (pow(p.alpha*(p.alpha + sqrt(p.alpha*p.alpha
						  - 4.*p.gamma*p.lambda))
			   - 2*p.gamma*p.lambda, 3/2.)
		       /(24.*p.lambda*p.lambda*sqrt(p.lambda)));
#else
  p.surface_tension = (p.alpha*p.alpha*p.alpha/(p.lambda*p.lambda*sqrt(p.lambda))
		       *(2.0*sqrt(2.0)/81.0));
#endif // BAG

  if(p.phimin <= 0.){
    fprintf(stderr, "phimin not set, defaulting to broken phase value. \n");
#ifdef BAG
    p.phimin = p.phi_0;
#else
    p.phimin =  (p.alpha*p.Tconst
		 + sqrt((p.alpha*p.Tconst)*(p.alpha*p.Tconst)
			- 4.0*p.lambda*p.gamma
			*(p.Tconst*p.Tconst - p.T0*p.T0))
		 )/(2.0*p.lambda);
#endif // BAG
  }
  if(p.R_critical <= 0.){
    fprintf(stderr, "R_critical not set, defaulting to gaussian ansatz. \n");
    p.R_critical = 2.0*p.surface_tension/(Vf(p,p.Tconst,0.0)
					  - Vf(p, p.Tconst, p.phimin));
  }
  p.R_scaled = p.scale*p.R_critical;


  
  // Report what we found
  fprintf(stderr,"-- Read parameters from %s:\n"
	  "-- dx %g, dt %g, N %d, steps %d, interval %d\n"
	  "-- k1 %g, k2 %g, k3 %g, C %g,\n"
	  "-- alpha %g, gamma %g, lambda %g\n"
	  "-- T0 %g, Tconst %g\n",
	  infile,
	  p.dx, p.dt, p.N, p.steps,
	  p.interval,
	  p.k1, p.k2, p.k3, p.C,
	  p.alpha, p.gamma, p.lambda,
	  p.T0, p.Tconst);


  return p;

}

