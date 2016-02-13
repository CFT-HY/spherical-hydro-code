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

  hydro_params parameters;

  int set_dx = 0;
  int set_dt = 0;
 
  int set_N = 0;
  int set_steps = 0;
  int set_interval = 0;

  int set_Cav = 0;
  int set_C = 0;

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
      parameters.dx = strtod(value,NULL);
      set_dx = 1;
    }
    else if(!strcasecmp(key,"dt")) {
      parameters.dt = strtod(value,NULL);
      set_dt = 1;
    }    
    else if(!strcasecmp(key,"N")) {
      parameters.N = strtol(value,NULL,10);
      set_N = 1;
    } 
    else if(!strcasecmp(key,"steps")) {
      parameters.steps = strtol(value,NULL,10);
      set_steps = 1;
    }
    else if(!strcasecmp(key,"interval")) {
      parameters.interval = strtol(value,NULL,10);
      set_interval = 1;
    }
    else if(!strcasecmp(key,"Cav")) {
      parameters.Cav = strtod(value,NULL);
      set_Cav = 1;
    }
    else if(!strcasecmp(key,"C")) {
      parameters.C = strtod(value,NULL);
      set_C = 1;
    }
    else if(!strcasecmp(key,"alpha")) {
      parameters.alpha = strtod(value,NULL);
      set_alpha = 1;
    }
    else if(!strcasecmp(key,"gamma")) {
      parameters.gamma = strtod(value,NULL);
      set_gamma = 1;
    }
    else if(!strcasecmp(key,"lambda")) {
      parameters.lambda = strtod(value,NULL);
      set_lambda = 1;
    }
    else if(!strcasecmp(key,"gstar")) {
      parameters.gstar = strtod(value,NULL);
      set_gstar = 1;
    }
    else if(!strcasecmp(key,"T0")) {
      parameters.T0 = strtod(value,NULL);
      set_T0 = 1;
    }
    else if(!strcasecmp(key,"Tconst")) {
      parameters.Tconst = strtod(value,NULL);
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
  } else if(!set_Cav) {
    fprintf(stderr, "Did not set parameter \'Cav\'\n");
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

  // Report what we found
  fprintf(stderr,"-- Read parameters from %s:\n"
	  "-- dx %g, dt %g, N %d, steps %d, interval %d\n"
	  "-- Cav %g, C %g,\n"
	  "-- alpha %g, gamma %g, lambda %g\n"
	  "-- T0 %g, Tconst %g\n",
	  infile,
	  parameters.dx, parameters.dt, parameters.N, parameters.steps,
	  parameters.interval,
	  parameters.Cav, parameters.C,
	  parameters.alpha, parameters.gamma, parameters.lambda,
	  parameters.T0, parameters.Tconst);


  return parameters;

}

