/* c_tour: the C snippet of docs/user-guide.md section 10, compiled as C, inside main(). It uses the guide's text
 * (the guide's first line, #include "dusk/dusk.h", plus <stdio.h> for fprintf and printf). PBE on water with the
 * geometry of the guide in bohr and exact integrals: examples/tour_more.cpp prints the same number from C++. */
#include <stdio.h>

#include "dusk/dusk.h"

int main(void) {
  const int Z[3] = {8, 1, 1};
  const double xyz[9] = {0, 0, 0.2226, 0, 1.4276, -0.8904, 0, -1.4276, -0.8904};   /* bohr */
  dusk_scf* s = dusk_create(3, Z, xyz, /*charge*/ 0, /*mult*/ 1, "def2-svp", NULL); /* aux: NULL, "auto" or a name */
  dusk_options o; dusk_options_default(&o); o.method = "pbe";
  dusk_set_options(s, &o);
  dusk_result r = {0}; r.struct_size = sizeof r;  /* zeroed: converged reads 0 if dusk_run fails */
  if (dusk_run(s, &r) < 0) fprintf(stderr, "%s\n", dusk_last_error());
  printf("E = %.10f\n", r.energy);
  dusk_destroy(s);
  return r.converged ? 0 : 1;
}
