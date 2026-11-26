/* molscf C API demo (compiled as C): water RHF/def2-SVP, then a callback perturbation. */
#include <stdio.h>

#include "molscf/molscf.h"

/* E_p = 0.5 * D00^2 (D00: first basis function, total density), dE_p/dD00 = D00 */
static double quadratic(void* user, size_t nbf, const double* D, double* F) {
  (void)user, (void)nbf;
  F[0] = D[0];
  return 0.5 * D[0] * D[0];
}

static int check(int status, const char* what) {
  if (status < 0) fprintf(stderr, "%s failed: %s\n", what, molscf_last_error());
  return status;
}

int main(void) {
  const double a = 1.8897261246; /* angstrom -> bohr */
  const int Z[3] = {8, 1, 1};
  const double xyz[9] = {0, 0, 0.117790 * a, 0, 0.755453 * a, -0.471161 * a, 0, -0.755453 * a, -0.471161 * a};
  molscf_scf* scf = molscf_create(3, Z, xyz, 0, 1, "def2-svp", NULL);
  if (!scf) {
    fprintf(stderr, "create failed: %s\n", molscf_last_error());
    return 1;
  }
  molscf_options opt;
  molscf_options_default(&opt);
  opt.verbosity = 0;
  molscf_result r;
  r.struct_size = sizeof r;
  int rc = 1;
  ptrdiff_t p;
  if (check(molscf_set_options(scf, &opt), "set_options") < 0) goto done;
  if (check(molscf_run(scf, &r), "run") < 0) goto done;
  printf("RHF/def2-SVP     E = %.10f  (%d iterations, converged %d)\n", r.energy, r.iterations, r.converged);

  p = molscf_add_callback(scf, quadratic, NULL, 0.01);
  if (check((int)p, "add_callback") < 0) goto done;
  if (check(molscf_run(scf, &r), "run") < 0) goto done;
  printf("with callback    E = %.10f  (perturbation term %.10f)\n", r.energy, r.e_perturbation);
  rc = 0;
done:
  molscf_destroy(scf);
  return rc;
}
