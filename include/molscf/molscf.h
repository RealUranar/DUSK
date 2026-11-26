/* molscf - C ABI (C99) over the C++ SCF library. Usable from C, Fortran (iso_c_binding) and, with a shared
 * build, Python (ctypes). Follows the conventions of gtoint/gtoint.h.
 *
 * GENERAL RULES
 *   - Functions return an int status (0 = MOLSCF_OK, negative = error), or NULL for a handle, or a negative
 *     ptrdiff_t for the perturbation index. molscf_run additionally returns 1 for "not converged" (the result
 *     is still filled). No C++ exception crosses this boundary. After a failure molscf_last_error() returns a
 *     message of the CALLING THREAD, valid until the next failing call on that thread; success leaves it alone.
 *   - molscf_scf is an opaque handle, not thread-safe (one thread at a time per handle). molscf_destroy
 *     accepts NULL.
 *   - Units: atomic units, lengths in bohr. Matrices are row-major (last index fastest), double.
 *   - Basis-function order is gtoint's (spherical, shells in atom order, m = -l..l of real solid harmonics,
 *     p order y z x; see "BASIS FUNCTION ORDER" in gtoint/gtoint.h).
 *   - Lengths are size_t and explicit on every array. Input lengths must match exactly (MOLSCF_ERR_INVALID_ARGUMENT);
 *     output capacities must be >= the required size (MOLSCF_ERR_BUFFER_TOO_SMALL, nothing is written).
 *   - Spin: 0 = alpha, 1 = beta. A restricted wavefunction has one set of orbitals: spin 1 returns the alpha one
 *     (for D this is the beta density, equal to the alpha one).
 *
 * NOT WRAPPED: molscf::scan. A C caller loops itself: molscf_set_strength + molscf_run, the next run restarts
 * from the previous orbitals.
 */
#ifndef MOLSCF_MOLSCF_H
#define MOLSCF_MOLSCF_H

#include <stddef.h>

/* MOLSCF_SHARED for consumers of a shared build, MOLSCF_BUILDING_SHARED while building it (no shared build yet). */
#if defined(MOLSCF_SHARED) || defined(MOLSCF_BUILDING_SHARED)
#if defined(_WIN32)
#if defined(MOLSCF_BUILDING_SHARED)
#define MOLSCF_API __declspec(dllexport)
#else
#define MOLSCF_API __declspec(dllimport)
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define MOLSCF_API __attribute__((visibility("default")))
#else
#define MOLSCF_API
#endif
#else
#define MOLSCF_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef enum molscf_status {
  MOLSCF_OK = 0,
  MOLSCF_NOT_CONVERGED = 1,          /* molscf_run only */
  MOLSCF_ERR_INVALID_ARGUMENT = -1,  /* NULL pointer, wrong length, bad index or enum */
  MOLSCF_ERR_BUFFER_TOO_SMALL = -2,
  MOLSCF_ERR_NO_RESULT = -3,         /* the accessor needs a finished molscf_run */
  MOLSCF_ERR_FAILED = -4             /* any exception of the C++ library (message in molscf_last_error) */
} molscf_status;

typedef struct molscf_scf molscf_scf;

/* enums of molscf::Options, as plain ints in the structs */
enum { MOLSCF_RESTRICTED = 0, MOLSCF_UNRESTRICTED = 1 };
enum { MOLSCF_JK_DIRECT = 0, MOLSCF_JK_STORED = 1, MOLSCF_JK_RI = 2, MOLSCF_JK_AUTO = 3 };
enum { MOLSCF_GUESS_CORE = 0, MOLSCF_GUESS_SAD = 1, MOLSCF_GUESS_SMALL_BASIS = 2, MOLSCF_GUESS_READ = 3 };
enum { MOLSCF_SECOND_ORDER_OFF = 0, MOLSCF_SECOND_ORDER_AUTO = 1, MOLSCF_SECOND_ORDER_ON = 2 };

/* Mirrors molscf::Options (see options.hpp for the meaning of every field). struct_size is sizeof(molscf_options)
 * of the CALLER's header: set by molscf_options_default; an older caller with a smaller struct passes its smaller
 * size and every field beyond it keeps its default. New fields are only ever appended. */
typedef struct molscf_options {
  size_t struct_size;
  const char* method;      /* "hf", "pbe", "hyb_gga_xc_b3lyp", ...; copied by molscf_set_options */
  int reference, jk, guess;
  int verbosity;           /* 0 silent, 1 one line per iteration, 2 timings */
  const char* guess_basis; /* for MOLSCF_GUESS_SMALL_BASIS */
  double conv_energy, conv_commutator, conv_gradient, conv_density_rms, conv_density_max;
  int max_iterations;
  int diis_size;
  int adiis;
  double adiis_threshold;
  double damping;
  double level_shift;
  int second_order;
  int incremental_fock;
  int full_rebuild_every;
  double integral_threshold;
  double linear_dependence;
  int grid_level;
  double memory_mb;
  int threads;             /* 0 = OpenMP default */
} molscf_options;

typedef struct molscf_result {
  size_t struct_size;      /* set by the caller to sizeof(molscf_result), the library writes at most that much */
  double energy;           /* total, including nuclear repulsion and perturbations */
  int iterations;
  int converged;
  double e_nuclear, e_one_electron, e_coulomb, e_exchange, e_xc, e_perturbation;
} molscf_result;

/* Quantities for molscf_get_matrix; sizes in doubles (nbf, nmo from molscf_get_dims). */
typedef enum molscf_quantity {
  MOLSCF_Q_OVERLAP = 0,  /* S, nbf*nbf, spin ignored */
  MOLSCF_Q_CORE_H = 1,   /* T + V_nuc without perturbations, nbf*nbf, spin ignored */
  MOLSCF_Q_C = 2,        /* MO coefficients, nbf*nmo, MOs in columns */
  MOLSCF_Q_EPS = 3,      /* orbital energies, nmo, ascending */
  MOLSCF_Q_D = 4,        /* spin density, nbf*nbf */
  MOLSCF_Q_F = 5,        /* converged Fock matrix (AO basis) of the spin, nbf*nbf */
  MOLSCF_Q_D_TOTAL = 6   /* alpha + beta density, nbf*nbf, spin ignored */
} molscf_quantity;

/* perturbation callbacks: E_p[D] and F = dE_p/dD for the TOTAL AO density D (nbf*nbf, symmetric). F arrives zeroed
 * and nbf*nbf long; return E_p. Called once per SCF iteration. */
typedef double (*molscf_callback_fn)(void* user, size_t nbf, const double* D, double* F);
/* optional second-order response: write F1 = sum_kl d2E_p/dD_ij dD_kl * dD_kl and return nonzero, or return 0
 * for "not available" (only slows second-order convergence). */
typedef int (*molscf_response_fn)(void* user, size_t nbf, const double* D, const double* dD, double* F1);

MOLSCF_API const char* molscf_last_error(void); /* never NULL, "" if none yet */

/* xyz[3*natom] bohr, Z[natom]. basis: a name known to the library or a Gaussian94 file path. aux: NULL (none, the
 * library chooses its JK method), "auto" (AutoAux) or an auxiliary basis name/path. NULL on failure. */
MOLSCF_API molscf_scf* molscf_create(size_t natom, const int* Z, const double* xyz, int charge, int multiplicity,
                                     const char* basis, const char* aux);
MOLSCF_API int molscf_destroy(molscf_scf* scf);

/* Effective core potentials by basis name or Gaussian94 file path (e.g. "def2-svp": the def2 ECPs of Rb-Rn). Call
 * before molscf_run. Returns the number of atoms that got an ECP (>= 0; 0 changes nothing) or a negative error. */
MOLSCF_API int molscf_set_ecp(molscf_scf* scf, const char* name_or_file);

MOLSCF_API int molscf_options_default(molscf_options* out);
MOLSCF_API int molscf_set_options(molscf_scf* scf, const molscf_options* opt);

/* Runs the SCF. Returns 0 converged, 1 not converged, negative error. *result may be NULL. A later run restarts
 * from the previous orbitals. */
MOLSCF_API int molscf_run(molscf_scf* scf, molscf_result* result);

/* nbf is always available; the others need a finished run. Any output pointer may be NULL. */
MOLSCF_API int molscf_get_dims(const molscf_scf* scf, size_t* nbf, size_t* nmo, int* nalpha, int* nbeta);
MOLSCF_API int molscf_get_matrix(const molscf_scf* scf, molscf_quantity what, int spin, double* out, size_t nout);

/* Perturbations, E_total = E_scf + sum strength * E_p. Return the perturbation index (>= 0) or a negative status. */
MOLSCF_API ptrdiff_t molscf_add_callback(molscf_scf* scf, molscf_callback_fn fn, void* user, double strength);
MOLSCF_API ptrdiff_t molscf_add_callback_response(molscf_scf* scf, molscf_callback_fn fn, molscf_response_fn response,
                                                  void* user, double strength);
/* E_p = Tr(D V), V[nbf*nbf] symmetric */
MOLSCF_API ptrdiff_t molscf_add_one_electron(molscf_scf* scf, const double* V, size_t nV, double strength);
/* E_p = -field . mu about origin (NULL = 0,0,0); field[3], origin[3] */
MOLSCF_API ptrdiff_t molscf_add_electric_field(molscf_scf* scf, const double* field, const double* origin, double strength);
/* point charges: charge[ncharge], xyz[3*ncharge] bohr */
MOLSCF_API ptrdiff_t molscf_add_point_charges(molscf_scf* scf, size_t ncharge, const double* charge, const double* xyz,
                                              double strength);
MOLSCF_API int molscf_set_strength(molscf_scf* scf, size_t index, double strength);

/* Start the next run of scf from the orbitals of `other` (finished run, same basis). Within one handle nothing is
 * needed: a second run already restarts from the previous orbitals. */
MOLSCF_API int molscf_set_guess_from(molscf_scf* scf, const molscf_scf* other);

/* Output of the last run. write_json: matrices != 0 also writes C, D and F. */
MOLSCF_API int molscf_write_molden(const molscf_scf* scf, const char* path);
MOLSCF_API int molscf_write_json(const molscf_scf* scf, const char* path, int matrices);

#ifdef __cplusplus
}
#endif
#endif
