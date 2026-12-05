/* dusk - C ABI (C99) over the C++ SCF library. Usable from C, Fortran (iso_c_binding) and, with a shared
 * build, Python (ctypes). Follows the conventions of bite/bite.h.
 *
 * GENERAL RULES
 *   - Functions return an int status (0 = DUSK_OK, negative = error), or NULL for a handle, or a negative
 *     ptrdiff_t for the perturbation index. dusk_run additionally returns 1 for "not converged" (the result
 *     is still filled). No C++ exception crosses this boundary. After a failure dusk_last_error() returns a
 *     message of the CALLING THREAD, valid until the next failing call on that thread; success leaves it alone.
 *   - dusk_scf is an opaque handle, not thread-safe (one thread at a time per handle). dusk_destroy
 *     accepts NULL.
 *   - Units: atomic units, lengths in bohr. Matrices are row-major (last index fastest), double.
 *   - Basis-function order is bite's (spherical, shells in atom order, m = -l..l of real solid harmonics,
 *     p order y z x; see "BASIS FUNCTION ORDER" in bite/bite.h).
 *   - Lengths are size_t and explicit on every array. Input lengths must match exactly (DUSK_ERR_INVALID_ARGUMENT);
 *     output capacities must be >= the required size (DUSK_ERR_BUFFER_TOO_SMALL, nothing is written).
 *   - Spin: 0 = alpha, 1 = beta. A restricted wavefunction has one set of orbitals: spin 1 returns the alpha one
 *     (for D this is the beta density, equal to the alpha one).
 *
 * NOT WRAPPED: dusk::scan. A C caller loops itself: dusk_set_strength + dusk_run, the next run restarts
 * from the previous orbitals.
 */
#ifndef DUSK_DUSK_H
#define DUSK_DUSK_H

#include <stddef.h>

/* DUSK_SHARED for consumers of a shared build, DUSK_BUILDING_SHARED while building it (no shared build yet). */
#if defined(DUSK_SHARED) || defined(DUSK_BUILDING_SHARED)
#if defined(_WIN32)
#if defined(DUSK_BUILDING_SHARED)
#define DUSK_API __declspec(dllexport)
#else
#define DUSK_API __declspec(dllimport)
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define DUSK_API __attribute__((visibility("default")))
#else
#define DUSK_API
#endif
#else
#define DUSK_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef enum dusk_status {
  DUSK_OK = 0,
  DUSK_NOT_CONVERGED = 1,          /* dusk_run only */
  DUSK_ERR_INVALID_ARGUMENT = -1,  /* NULL pointer, wrong length, bad index or enum */
  DUSK_ERR_BUFFER_TOO_SMALL = -2,
  DUSK_ERR_NO_RESULT = -3,         /* the accessor needs a finished dusk_run */
  DUSK_ERR_FAILED = -4             /* any exception of the C++ library (message in dusk_last_error) */
} dusk_status;

typedef struct dusk_scf dusk_scf;

/* enums of dusk::Options, as plain ints in the structs */
/* DUSK_RESTRICTED_OPEN: ROHF / ROKS, HIGHLY EXPERIMENTAL, DO NOT USE YET (see dusk::Reference in options.hpp) */
enum { DUSK_RESTRICTED = 0, DUSK_UNRESTRICTED = 1, DUSK_RESTRICTED_OPEN = 2 };
enum { DUSK_JK_DIRECT = 0, DUSK_JK_STORED = 1, DUSK_JK_RI = 2, DUSK_JK_AUTO = 3 };
enum { DUSK_GUESS_CORE = 0, DUSK_GUESS_SAD = 1, DUSK_GUESS_SMALL_BASIS = 2, DUSK_GUESS_READ = 3 };
enum { DUSK_SECOND_ORDER_OFF = 0, DUSK_SECOND_ORDER_AUTO = 1, DUSK_SECOND_ORDER_ON = 2 };
enum { DUSK_SPILL_AUTO = 0, DUSK_SPILL_NEVER = 1, DUSK_SPILL_ALWAYS = 2 };

/* Mirrors dusk::Options (see options.hpp for the meaning of every field). struct_size is sizeof(dusk_options)
 * of the CALLER's header: set by dusk_options_default; an older caller with a smaller struct passes its smaller
 * size and every field beyond it keeps its default. New fields are only ever appended. */
typedef struct dusk_options {
  size_t struct_size;
  const char* method;      /* "hf", "pbe", "hyb_gga_xc_b3lyp", ...; copied by dusk_set_options; double hybrids
                              ("b2plyp", ...) are refused (no MP2 part here) */
  int reference, jk, guess;
  int verbosity;           /* 0 silent, 1 one line per iteration, 2 timings */
  const char* guess_basis; /* for DUSK_GUESS_SMALL_BASIS */
  double conv_energy, conv_commutator, conv_gradient, conv_density_rms, conv_density_max;
  int max_iterations;
  int diis_size;
  int adiis;
  double adiis_threshold;
  double damping;
  double level_shift;
  int second_order;
  int incremental_fock;    /* build J/K and Vxc from the change since the last full build */
  int full_rebuild_every;
  double integral_threshold;
  double linear_dependence;
  int grid_level;
  double memory_mb;
  int threads;             /* 0 = OpenMP default */
  const char* eri_file;    /* stored-integral file (Options::eri_file); NULL = none; copied */
  int warm_start_second_order;
  /* appended: the solver features of NoSpherA2's SCF_solver (options.hpp); dusk_options_default gives the defaults.
   * reserved0 lies in the tail padding of the previous version, which an older caller's struct_size includes: ignored. */
  int reserved0;
  int stability_check, confirm_convergence, soscf;
  double soscf_start, second_order_start;
  int rescues;
  double level_shift_off, damping_off, broken_symmetry;
  int check_hessian;
  double full_rebuild_drop;
  int conv_gradient_norm, conv_commutator_ao; /* Convergence::gradient_norm, commutator_ao */
  int damping_eases;                          /* Options::damping_eases */
  int reserved1;                              /* lies in the tail padding of the previous version: ignored */
  int ri_single_precision;                    /* Options::ri_single_precision */
  int reserved2;                              /* lies in the tail padding of the previous version: ignored */
  const char* scratch_dir;                    /* Options::scratch_dir; NULL = current directory; copied */
  int spill;                                  /* Options::spill, DUSK_SPILL_* */
} dusk_options;

typedef struct dusk_result {
  size_t struct_size;      /* set by the caller to sizeof(dusk_result), the library writes at most that much */
  double energy;           /* total, including nuclear repulsion and perturbations */
  int iterations;
  int converged;
  double e_nuclear, e_one_electron, e_coulomb, e_exchange, e_xc, e_perturbation;
  double lowest_hessian_eigenvalue; /* NaN unless the second-order solver ran and converged; appended: older callers keep working */
  int fock_builds, response_builds; /* J/K builds of this run (Result::fock_builds, response_builds) */
  /* appended: Result::s_squared, stability_follows, rescues, hessian_check (NaN unless checked) and Result::criteria */
  double s_squared;
  int stability_follows, rescues;
  double hessian_check;
  double crit_energy, crit_commutator, crit_gradient, crit_density_rms, crit_density_max;
} dusk_result;

/* Quantities for dusk_get_matrix; sizes in doubles (nbf, nmo from dusk_get_dims). */
typedef enum dusk_quantity {
  DUSK_Q_OVERLAP = 0,  /* S, nbf*nbf, spin ignored */
  DUSK_Q_CORE_H = 1,   /* T + V_nuc without perturbations, nbf*nbf, spin ignored */
  DUSK_Q_C = 2,        /* MO coefficients, nbf*nmo, MOs in columns */
  DUSK_Q_EPS = 3,      /* orbital energies, nmo, ascending */
  DUSK_Q_D = 4,        /* spin density, nbf*nbf */
  DUSK_Q_F = 5,        /* converged Fock matrix (AO basis) of the spin, nbf*nbf */
  DUSK_Q_D_TOTAL = 6   /* alpha + beta density, nbf*nbf, spin ignored */
} dusk_quantity;

/* perturbation callbacks: E_p[D] and F = dE_p/dD for the TOTAL AO density D (nbf*nbf, symmetric). F arrives zeroed
 * and nbf*nbf long; return E_p. Called once per SCF iteration. */
typedef double (*dusk_callback_fn)(void* user, size_t nbf, const double* D, double* F);
/* optional second-order response: write F1 = sum_kl d2E_p/dD_ij dD_kl * dD_kl and return nonzero, or return 0
 * for "not available" (only slows second-order convergence). D is always that of the most recent dusk_callback_fn call. */
typedef int (*dusk_response_fn)(void* user, size_t nbf, const double* D, const double* dD, double* F1);
/* after every Fock build of dusk_run (dusk::IterationInfo): e_p[nterm] are the perturbation energies without strength */
typedef void (*dusk_iteration_fn)(void* user, int iteration, double energy, double energy_change, double commutator,
                                  int second_order, size_t nterm, const double* e_p);

DUSK_API const char* dusk_last_error(void); /* never NULL, "" if none yet */

/* xyz[3*natom] bohr, Z[natom]. basis: a name known to the library or a Gaussian94 file path. aux: NULL (none, the
 * library chooses its JK method), "auto" (AutoAux) or an auxiliary basis name/path. NULL on failure. */
DUSK_API dusk_scf* dusk_create(size_t natom, const int* Z, const double* xyz, int charge, int multiplicity,
                                     const char* basis, const char* aux);
DUSK_API int dusk_destroy(dusk_scf* scf);

/* A basis as shells, for a host with its own basis library (dusk::Input's per-atom shells): shell k sits on atom atom[k]
 * (0-based), has angular momentum l[k] and nprim[k] primitives; exponents and coefficients hold them shell after shell
 * (sum of nprim entries each). One contracted function per shell, coefficients of normalised primitives (the Gaussian94
 * convention), spherical functions in DUSK's order: atom by atom, shells in the order given. */
typedef struct dusk_shells {
  size_t nshell;
  const int* atom;
  const int* l;
  const int* nprim;
  const double* exponents;
  const double* coefficients;
} dusk_shells;
/* As dusk_create with the orbital basis (and, unless aux is NULL, the auxiliary basis of density fitting) given as shells.
 * Every atom needs at least one orbital shell. NULL on failure (dusk_last_error). */
DUSK_API dusk_scf* dusk_create_shells(size_t natom, const int* Z, const double* xyz, int charge, int multiplicity,
                                      const dusk_shells* basis, const dusk_shells* aux);

/* Effective core potentials by basis name or Gaussian94 file path (e.g. "def2-svp": the def2 ECPs of Rb-Rn). Call
 * before dusk_run. Returns the number of atoms that got an ECP (>= 0; 0 changes nothing) or a negative error. */
DUSK_API int dusk_set_ecp(dusk_scf* scf, const char* name_or_file);

DUSK_API int dusk_options_default(dusk_options* out);
DUSK_API int dusk_set_options(dusk_scf* scf, const dusk_options* opt);

/* Runs the SCF. Returns 0 converged, 1 not converged, negative error. *result may be NULL. A later run restarts
 * from the previous orbitals. */
DUSK_API int dusk_run(dusk_scf* scf, dusk_result* result);

/* nbf is always available; the others need a finished run. Any output pointer may be NULL. */
DUSK_API int dusk_get_dims(const dusk_scf* scf, size_t* nbf, size_t* nmo, int* nalpha, int* nbeta);
DUSK_API int dusk_get_matrix(const dusk_scf* scf, dusk_quantity what, int spin, double* out, size_t nout);

/* Analytic nuclear gradient dE/dR of the energy of the last dusk_run (dusk::SCF::gradient): out[3*natom], row-major
 * [atom][x y z], hartree/bohr, atoms in the order of dusk_create; the force is its negative. nout >= 3*natom.
 * grid_response (DFT only, ignored for HF): nonzero also differentiates the quadrature (weights and points moving with
 * the atoms; the C++ default), 0 holds it fixed. Covered: RHF, UHF and Kohn-Sham, exact or density-fitted integrals,
 * with or without ECPs. DUSK_ERR_NO_RESULT without a finished run; DUSK_ERR_FAILED with the reason in dusk_last_error
 * for a run that did not converge, an option, ECP or perturbation strength changed (or a perturbation added) since
 * the run (the run stamp of dusk::Result: dusk_run again), and every case SCF::gradient does not cover
 * (ROHF, a callback or one-electron perturbation with a non-zero strength, ...). Electric fields and point charges
 * are differentiated. Nothing is written on failure. */
DUSK_API int dusk_nuclear_gradient(dusk_scf* scf, int grid_response, double* out, size_t nout);

/* Gradient of the energy of the last dusk_run with respect to the source coordinates of perturbation `index`
 * (dusk::SCF::source_gradient; already times its strength): for dusk_add_point_charges out[3*ncharge], row-major
 * [charge][x y z], hartree/bohr; the force on a charge is its negative (QM/MM). A perturbation without sources writes
 * nothing and returns 0. DUSK_ERR_BUFFER_TOO_SMALL names the size needed; failures as dusk_nuclear_gradient. */
DUSK_API int dusk_source_gradient(dusk_scf* scf, size_t index, double* out, size_t nout);

/* Perturbations, E_total = E_scf + sum strength * E_p. Return the perturbation index (>= 0) or a negative status. */
DUSK_API ptrdiff_t dusk_add_callback(dusk_scf* scf, dusk_callback_fn fn, void* user, double strength);
DUSK_API ptrdiff_t dusk_add_callback_response(dusk_scf* scf, dusk_callback_fn fn, dusk_response_fn response,
                                                  void* user, double strength);
/* E_p = Tr(D V), V[nbf*nbf] symmetric */
DUSK_API ptrdiff_t dusk_add_one_electron(dusk_scf* scf, const double* V, size_t nV, double strength);
/* E_p = -field . mu about origin (NULL = 0,0,0); field[3], origin[3] */
DUSK_API ptrdiff_t dusk_add_electric_field(dusk_scf* scf, const double* field, const double* origin, double strength);
/* point charges: charge[ncharge], xyz[3*ncharge] bohr */
DUSK_API ptrdiff_t dusk_add_point_charges(dusk_scf* scf, size_t ncharge, const double* charge, const double* xyz,
                                              double strength);
DUSK_API int dusk_set_strength(dusk_scf* scf, size_t index, double strength);
/* fn NULL removes the callback */
DUSK_API int dusk_set_iteration_callback(dusk_scf* scf, dusk_iteration_fn fn, void* user);

/* Start the next run of scf from the orbitals of `other` (finished run, same basis). Within one handle nothing is
 * needed: a second run already restarts from the previous orbitals. */
DUSK_API int dusk_set_guess_from(dusk_scf* scf, const dusk_scf* other);

/* Output of the last run. write_json: matrices != 0 also writes C, D and F. */
DUSK_API int dusk_write_molden(const dusk_scf* scf, const char* path);
DUSK_API int dusk_write_json(const dusk_scf* scf, const char* path, int matrices);

#ifdef __cplusplus
}
#endif
#endif
