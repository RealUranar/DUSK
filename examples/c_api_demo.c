/* dusk C API demo (compiled as C): water RHF/def2-SVP and its nuclear gradient, then a callback perturbation. */
#include <stdio.h>

#include "dusk/dusk.h"

/* E_p = 0.5 * D00^2 (D00: first basis function, total density), dE_p/dD00 = D00 */
static double quadratic(void* user, size_t nbf, const double* D, double* F) {
  (void)user, (void)nbf;
  F[0] = D[0];
  return 0.5 * D[0] * D[0];
}

static int check(int status, const char* what) {
  if (status < 0) fprintf(stderr, "%s failed: %s\n", what, dusk_last_error());
  return status;
}

int main(void) {
  const double a = 1.8897261246; /* angstrom -> bohr */
  const int Z[3] = {8, 1, 1};
  const double xyz[9] = {0, 0, 0.117790 * a, 0, 0.755453 * a, -0.471161 * a, 0, -0.755453 * a, -0.471161 * a};
  dusk_scf* scf = dusk_create(3, Z, xyz, 0, 1, "def2-svp", NULL);
  if (!scf) {
    fprintf(stderr, "create failed: %s\n", dusk_last_error());
    return 1;
  }
  dusk_options opt;
  dusk_options_default(&opt);
  opt.verbosity = 0;
  dusk_result r;
  r.struct_size = sizeof r;
  int rc = 1;
  ptrdiff_t p;
  double g[9]; /* dE/dR, [atom][x y z] */
  if (check(dusk_set_options(scf, &opt), "set_options") < 0) goto done;
  if (check(dusk_run(scf, &r), "run") < 0) goto done;
  printf("RHF/def2-SVP     E = %.10f  (%d iterations, converged %d)\n", r.energy, r.iterations, r.converged);
  if (check(dusk_nuclear_gradient(scf, 1, g, 9), "nuclear_gradient") < 0) goto done;
  printf("                 dE/dz(O) = %.8f hartree/bohr\n", g[2]);

  p = dusk_add_callback(scf, quadratic, NULL, 0.01);
  if (check((int)p, "add_callback") < 0) goto done;
  if (check(dusk_run(scf, &r), "run") < 0) goto done;
  printf("with callback    E = %.10f  (perturbation term %.10f)\n", r.energy, r.e_perturbation);
  rc = 0;
done:
  dusk_destroy(scf);
  return rc;
}
