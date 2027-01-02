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
 * from the previous orbitals. Post-HF methods (except the MP2 part of double hybrids), TDDFT and response
 * properties are C++ only.
 *
 * VERSIONING: every struct starts with struct_size. New fields are only ever appended (never reordered or removed),
 * so a caller compiled against an older dusk.h passes its smaller struct_size: options beyond it keep their
 * defaults, results beyond it are not written, and struct_size itself is left as the caller set it.
 * No function writes or reads more of a caller's struct than its struct_size. The option structs are filled by
 * dusk_*_options_init(out, struct_size): the defaults of the first struct_size bytes (at most the library's own
 * size), out->struct_size = struct_size. The dusk_*_options_default(out) names below are macros for
 * init(out, sizeof) of THIS header; the exported functions of the same names (ABI of older callers that did not pass
 * a size) write only the struct of their first published header: dusk_options that of main 6567afa (up to `spill`),
 * dusk_opt_options the whole first one, dusk_freq_options up to reserved0 (without the qrrho fields). A binding that
 * calls the library directly (ctypes, Fortran bind(C)) calls the *_init functions with the size of its own struct.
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
  DUSK_NOT_CONVERGED = 1,          /* dusk_run and dusk_optimize only */
  DUSK_ERR_INVALID_ARGUMENT = -1,  /* NULL pointer, wrong length, bad index or enum */
  DUSK_ERR_BUFFER_TOO_SMALL = -2,
  DUSK_ERR_NO_RESULT = -3,         /* the accessor needs a finished dusk_run */
  DUSK_ERR_FAILED = -4             /* any exception of the C++ library (message in dusk_last_error) */
} dusk_status;

typedef struct dusk_scf dusk_scf;

/* enums of dusk::Options, as plain ints in the structs */
/* DUSK_RESTRICTED_OPEN: ROHF / ROKS, HIGHLY EXPERIMENTAL, DO NOT USE YET (see dusk::Reference in options.hpp) */
enum { DUSK_RESTRICTED = 0, DUSK_UNRESTRICTED = 1, DUSK_RESTRICTED_OPEN = 2 };
/* DUSK_JK_COSX: semi-numerical exchange (dusk::JKMethod::COSX, docs/cosx.md); gradient, opt and freq (finite differences) with cosx_overlap_fit = 0 only */
enum { DUSK_JK_DIRECT = 0, DUSK_JK_STORED = 1, DUSK_JK_RI = 2, DUSK_JK_AUTO = 3, DUSK_JK_COSX = 4 };
enum { DUSK_GUESS_CORE = 0, DUSK_GUESS_SAD = 1, DUSK_GUESS_SMALL_BASIS = 2, DUSK_GUESS_READ = 3 };
enum { DUSK_SECOND_ORDER_OFF = 0, DUSK_SECOND_ORDER_AUTO = 1, DUSK_SECOND_ORDER_ON = 2 };
enum { DUSK_SPILL_AUTO = 0, DUSK_SPILL_NEVER = 1, DUSK_SPILL_ALWAYS = 2 };
enum { DUSK_RELATIVITY_NONE = 0, DUSK_RELATIVITY_X2C = 1 };                     /* dusk::Relativity */
enum { DUSK_SOLVENT_CPCM = 0, DUSK_SOLVENT_IEFPCM = 1, DUSK_SOLVENT_COSMO = 2 }; /* dusk::SolventModel */
enum { DUSK_GRID_PRUNING_ON = 0, DUSK_GRID_PRUNING_OFF = 1, DUSK_GRID_PRUNING_CORE = 2 }; /* dusk::GridPruning */

/* Mirrors dusk::Options (see options.hpp for the meaning of every field). struct_size is sizeof(dusk_options)
 * of the CALLER's header: set by dusk_options_init / dusk_options_default; an older caller with a smaller struct passes its smaller
 * size and every field beyond it keeps its default. New fields are only ever appended. */
typedef struct dusk_options {
  size_t struct_size;
  const char* method;      /* "hf", "pbe", "hyb_gga_xc_b3lyp", ...; copied by dusk_set_options; double hybrids
                              ("b2plyp", ...) run their MP2 part (exact integrals) inside dusk_run: see dusk_result */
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
  int reserved3;                              /* lies in the tail padding of the previous version: ignored */
  int nl_grid_level;                          /* Options::nl_grid_level (VV10 grid, 1..5; 0 = two levels below grid_level) */
  int grid_radial_points;                     /* Options::grid_radial_points (0 = from grid_level) */
  int hessian_df;                             /* Options::hessian_df; needs dusk_set_hessian_aux_basis */
  int reserved4;                              /* tail padding */
  /* appended (2026-12-19): X2C, implicit solvent, COSX, RI mixed precision. A caller whose struct_size ends before
   * `relativity` keeps the defaults of all of them. Every value is checked by dusk_set_options (DUSK_ERR_INVALID_ARGUMENT,
   * the live options unchanged). */
  int relativity;                             /* Options::relativity, DUSK_RELATIVITY_*; X2C: all-electron only */
  int solvent_model;                          /* Options::solvent.model, DUSK_SOLVENT_* */
  double light_speed;                         /* Options::light_speed, finite and > 0 (atomic units) */
  const char* solvent_name;                   /* Options::solvent.name ("water", "dmso", ...; dusk::solvent_names());
                                                 NULL or "" = none unless solvent_eps; copied; an unknown name is refused */
  double solvent_eps;                         /* Options::solvent.eps: 0 = from the name, else > 1 (may be infinite) */
  int solvent_lebedev_points;                 /* Options::solvent.lebedev_points: 50, 110, 194, 302, 434 or 1454 */
  int cosx_grid_level;                        /* Options::cosx_grid_level, 1..5 (DUSK_JK_COSX) */
  double solvent_radii_scale;                 /* Options::solvent.radii_scale, finite and > 0 */
  double solvent_probe_radius;                /* Options::solvent.probe_radius, angstrom, finite and >= 0 */
  int cosx_overlap_fit;                       /* Options::cosx_overlap_fit */
  int ri_mixed_precision;                     /* Options::ri_mixed_precision */
  /* appended (2026-12-20). A caller whose struct_size ends before it keeps DUSK_GRID_PRUNING_ON. */
  int grid_pruning;                           /* Options::grid_pruning, DUSK_GRID_PRUNING_* (ON: the grid of before) */
  int reserved5;                              /* tail padding, ignored */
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
  /* appended: double hybrids (Options::method "b2plyp", ...). dusk_run then adds the MP2 part (dusk::double_hybrid,
   * exact integrals, chemical frozen core): `energy` is the double-hybrid total, e_scf the SCF part. Other methods:
   * double_hybrid = 0, e_scf = energy and the rest 0. */
  int double_hybrid;
  int frozen_core;         /* frozen orbitals per spin of the MP2 part */
  double e_scf, e_mp2_os, e_mp2_ss, e_pt2, e_dispersion;
  /* appended (2026-12-19): the reaction-field energy of the implicit solvent (Result::components["solvent"]), part
   * of `energy`; 0 without a solvent */
  double e_solvent;
  /* appended (2026-12-19): 0 only if the Davidson behind lowest_hessian_eigenvalue stopped at its cap of Hessian
   * products without reaching its tolerance (Result::hessian_eigenvalue_converged); 1 otherwise, also when no check ran
   * (lowest_hessian_eigenvalue NaN) */
  int hessian_eigenvalue_converged;
  int reserved0;           /* tail padding of the previous version */
  /* appended (2026-12-30): Result::symmetry_order (operations of dusk_set_symmetry in use at the end of the run, 1: none)
   * and Result::symmetry_broken (a spin density did not have the symmetry, which was dropped) */
  int symmetry_order;
  int symmetry_broken;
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

/* Auxiliary basis of dusk_options.hessian_df (SCF::set_hessian_aux_basis): "auto" (AutoAux) or a basis name/path. */
DUSK_API int dusk_set_hessian_aux_basis(dusk_scf* scf, const char* aux);

/* POINT-GROUP SYMMETRY (docs/symmetry.md). An operation is 12 doubles: W[9] (row-major, orthogonal) and t[3] (bohr),
 * r -> W r + t.
 *
 * dusk_find_symmetry (dusk::find_symmetry) looks for the point group of a geometry within `tolerance` (bohr, finite and
 * > 0; 1e-3 is the C++ default) and moves the atoms to exactly symmetric positions: call it before dusk_create and give
 * that the new xyz[3*natom] (in/out). ops receives 12 * *nop doubles (identity first), nops >= 12 * *nop is its
 * capacity (12 * 120 is enough for every finite group found here); *shift (may be NULL) the largest displacement, bohr.
 * *nop = 1: no symmetry found, xyz unchanged. Nothing is written on failure. */
DUSK_API int dusk_find_symmetry(size_t natom, const int* Z, double* xyz, double tolerance, double* ops, size_t nops,
                                size_t* nop, double* shift);
/* dusk::SCF::set_symmetry with nop operations (ops[12*nop]), e.g. from dusk_find_symmetry or the site symmetry of a
 * crystal; nop = 0 removes it (ops may be NULL). The atoms must already sit on their images (1e-10 bohr) and the
 * operations form a group: DUSK_ERR_FAILED otherwise, the handle then keeps what it had. dusk_run uses it;
 * dusk_optimize and finite-difference dusk_frequencies (their SCFs move the atoms) run without it. */
DUSK_API int dusk_set_symmetry(dusk_scf* scf, size_t nop, const double* ops);
/* dusk::symmetrise for a host that has its own operations (site symmetry of a crystal, coordinates rounded as in a
 * CIF): makes ops[12*nop] (in/out) an exact group and moves the atoms xyz[3*natom] (in/out, bohr) onto exactly
 * symmetric positions, so that dusk_set_symmetry accepts them; *shift (may be NULL) the largest displacement. An atom
 * may be up to 0.1 bohr from its image. DUSK_ERR_FAILED, nothing written, if the operations are no group or do not
 * permute the atoms. Call before dusk_create. */
DUSK_API int dusk_symmetrise(size_t natom, const int* Z, double* xyz, size_t nop, double* ops, double* shift);

/* Defaults of the first struct_size bytes of *out (at most sizeof(dusk_options) of the library), out->struct_size =
 * struct_size; nothing beyond is written. struct_size < 2 * sizeof(size_t) or out NULL: DUSK_ERR_INVALID_ARGUMENT. */
DUSK_API int dusk_options_init(dusk_options* out, size_t struct_size);
/* ABI of callers compiled before dusk_options_init: writes the main-6567afa struct only (see VERSIONING). */
DUSK_API int (dusk_options_default)(dusk_options* out);
#define dusk_options_default(out) dusk_options_init((out), sizeof(dusk_options))
DUSK_API int dusk_set_options(dusk_scf* scf, const dusk_options* opt);

/* Runs the SCF. Returns 0 converged, 1 not converged, negative error. *result may be NULL. A later run restarts
 * from the previous orbitals. */
DUSK_API int dusk_run(dusk_scf* scf, dusk_result* result);

/* nbf is always available; the others need a finished run. Any output pointer may be NULL. */
DUSK_API int dusk_get_dims(const dusk_scf* scf, size_t* nbf, size_t* nmo, int* nalpha, int* nbeta);
DUSK_API int dusk_get_matrix(const dusk_scf* scf, int what /* a dusk_quantity; validated as a plain int */, int spin, double* out, size_t nout);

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

/* GEOMETRY OPTIMISATION AND FREQUENCIES (dusk/opt.hpp, dusk/hessian.hpp; user guide section 12). Both build one SCF
 * per geometry the way the handle was built: dusk_create's basis and aux names (dusk_create_shells: the shells move
 * with their atoms), the ECP of dusk_set_ecp, the basis of dusk_set_hessian_aux_basis and the options of the last
 * dusk_set_options, at the handle's geometry, charge and multiplicity; each run starts from the previous geometry's
 * orbitals. The handle itself is not changed (its geometry, result and orbitals stay). A handle with perturbations
 * (dusk_add_*) is refused (DUSK_ERR_INVALID_ARGUMENT): their data belong to one geometry. The iteration callback is
 * not called. Every case dusk_nuclear_gradient refuses (ROHF, X2C, COSX with its overlap fit, an SCF that does not converge, ...) gives
 * DUSK_ERR_FAILED. They take as long as their SCF runs and gradients (frequencies: 6 natom + 1 of them). */
enum { DUSK_OPT_REDUNDANT = 0, DUSK_OPT_CARTESIAN = 1 }; /* dusk::OptCoordinates */
typedef struct dusk_opt_options {       /* dusk::OptOptions; struct_size as dusk_options */
  size_t struct_size;
  double conv_energy, conv_grms, conv_gmax, conv_drms, conv_dmax; /* OptConvergence (geomeTRIC GAU), each >= 0 */
  int coordinates;                      /* DUSK_OPT_* */
  int max_steps;                        /* energy+gradient evaluations, >= 1 */
  double trust, trust_max, trust_min;   /* trust radii, bohr/rad: trust > 0, 0 < trust_min <= trust_max, finite */
  int grid_response;                    /* as dusk_nuclear_gradient; default 1 */
  int verbosity;                        /* 1: one line per evaluation on stdout */
} dusk_opt_options;
typedef struct dusk_opt_result {        /* dusk::OptResult; struct_size set by the caller as for dusk_result */
  size_t struct_size;
  double energy;                        /* at the final geometry (the minimum when converged) */
  int converged;
  int steps;                            /* OptResult::evaluations: energy+gradient evaluations, rejected ones included */
  int cartesian;                        /* some step was taken in Cartesian coordinates */
  int scf_iterations;                   /* SCF iterations summed over all evaluations */
  double grms, gmax;                    /* gradient at the final geometry as OptConvergence measures it, hartree/bohr */
} dusk_opt_result;
DUSK_API int dusk_opt_options_init(dusk_opt_options* out, size_t struct_size); /* as dusk_options_init */
DUSK_API int (dusk_opt_options_default)(dusk_opt_options* out);                 /* first layout (VERSIONING) */
#define dusk_opt_options_default(out) dusk_opt_options_init((out), sizeof(dusk_opt_options))
/* Minimises the energy from the handle's geometry (dusk::optimize_scf). opt NULL = defaults. xyz: out[3*natom], bohr,
 * the final geometry, nxyz >= 3*natom (checked before anything runs); result may be NULL. Returns 0 converged, 1 not
 * converged in max_steps (result and xyz are still written), negative error (nothing written). */
DUSK_API int dusk_optimize(dusk_scf* scf, const dusk_opt_options* opt, dusk_opt_result* result, double* xyz,
                           size_t nxyz);

typedef struct dusk_freq_options {      /* dusk::HessianOptions and the arguments of dusk::thermo */
  size_t struct_size;
  double step;                          /* central-difference step, bohr, finite and > 0 (default 1e-3) */
  double temperature;                   /* K, finite and > 0 (298.15) */
  double pressure;                      /* Pa, finite and > 0 (101325) */
  int symmetry_number;                  /* rotational symmetry number, >= 1 (water 2, NH3 3, CH4 12); 0 (default):
                                           detected from the geometry (dusk::rotational_symmetry_number) */
  int grid_response;                    /* as dusk_nuclear_gradient; default 1 */
  int verbosity;                        /* 1: one line per displacement on stdout */
  int reserved0;                        /* padding, ignored */
  /* appended 2026-12-19 (older struct_size: the defaults) */
  double qrrho_freq0;                   /* cm^-1, > 0 (100) */
  double qrrho_bav;                     /* kg m^2, >= 0 (1e-44); 0: the molecule's mean moment of inertia */
  double symmetry_tolerance;            /* bohr, > 0 (1e-2), for symmetry_number 0 */
  int qrrho;                            /* 0 (default): RRHO; DUSK_QRRHO_ENTROPY | DUSK_QRRHO_ENTHALPY: quasi-RRHO */
  int reserved1;                        /* padding, ignored */
  /* appended 2026-12-20 (older struct_size: the defaults, i.e. finite differences as before) */
  int method;                           /* DUSK_FREQ_FD (default) or DUSK_FREQ_ANALYTIC */
  int cphf_max_iterations;              /* analytic: >= 1 (60); an error when reached */
  double cphf_tolerance;                /* analytic: largest CPHF residual element, hartree, finite and > 0 (1e-9) */
  int cphf_batch;                       /* analytic: right-hand sides per response call, >= 0 (0: by Options::memory_mb) */
  int reserved2;                        /* padding, ignored */
} dusk_freq_options;
enum { DUSK_FREQ_FD = 0,                /* dusk::hessian_fd_scf: 6 natom + 1 SCFs */
       DUSK_FREQ_ANALYTIC = 1 };        /* dusk::hessian_analytic on the handle's last run (dusk_run first); the step is
                                           not used, grid_response 0 holds the Kohn-Sham grid fixed (laplacian meta-GGAs:
                                           semi-numerical, XC part by finite differences with the grid moving,
                                           dusk/hessian.hpp); refusals as the library's */
enum { DUSK_QRRHO_ENTROPY = 1,          /* Grimme 2012 entropy (ThermoOptions::qrrho_entropy) */
       DUSK_QRRHO_ENTHALPY = 2 };       /* Li/Head-Gordon 2015 energy (ThermoOptions::qrrho_enthalpy) */
typedef struct dusk_freq_result {       /* dusk::HessianResult, Frequencies, Thermo; struct_size as dusk_result */
  size_t struct_size;
  double energy;                        /* electronic energy E0 at the handle's geometry */
  int nvib;                             /* 3 natom - n_external: the frequencies written */
  int imaginary;                        /* modes with a negative force constant (negative frequencies) */
  int linear;                           /* linear molecule (n_external 5) */
  int evaluations;                      /* 6 natom + 1 */
  double asymmetry;                     /* HessianResult::asymmetry, hartree/bohr^2 */
  double zpe;                           /* zero-point energy (included in e_vib), hartree */
  double e_trans, e_rot, e_vib;         /* thermal energies, hartree */
  double s_elec, s_trans, s_rot, s_vib; /* entropies, hartree/K */
  double cv;                            /* heat capacity at constant volume, hartree/K */
  double u, h, s, g;                    /* E0 + thermal energies; u + kT; total entropy (hartree/K); h - T s */
  double rotational_constants[3];       /* GHz, A >= B >= C (0 for a vanishing moment) */
  int symmetry_number;                  /* the one used (appended 2026-12-19) */
  int symmetry_detected;                /* 1: symmetry_number came from the geometry */
  int cphf_iterations;                  /* method analytic: CPHF iterations (0 for finite differences; appended 2026-12-20) */
  int reserved0;                        /* padding, ignored */
} dusk_freq_result;
DUSK_API int dusk_freq_options_init(dusk_freq_options* out, size_t struct_size); /* as dusk_options_init */
DUSK_API int (dusk_freq_options_default)(dusk_freq_options* out); /* first layout, up to reserved0 (VERSIONING) */
#define dusk_freq_options_default(out) dusk_freq_options_init((out), sizeof(dusk_freq_options))
/* Hessian by central differences of analytic gradients at the handle's geometry (dusk::hessian_fd_scf; with
 * dusk_freq_options.method DUSK_FREQ_ANALYTIC the analytic one, dusk::hessian_analytic, of the last dusk_run: result.evaluations 1,
 * DUSK_ERR_NO_RESULT without a run), harmonic
 * frequencies (dusk::frequencies, isotope-averaged masses) and (quasi-)RRHO thermochemistry (dusk::thermo). It is only as
 * exact as the gradients: tighten the SCF convergence (dusk_cli task=freq uses tight and commutator 1e-9; the
 * default convergence is ~2e-4 hartree/bohr^2 off). freq NULL = defaults; result may be NULL. frequencies: NULL or
 * out[>= 3*natom], cm^-1, ascending, imaginary ones negative, the first result.nvib written. hessian: NULL or
 * out[>= 9*natom*natom], hartree/bohr^2, row-major, index 3*atom + xyz, symmetrised. Capacities are checked before
 * anything runs. Valid at a stationary point (dusk_optimize first). */
DUSK_API int dusk_frequencies(dusk_scf* scf, const dusk_freq_options* freq, dusk_freq_result* result,
                              double* frequencies, size_t nfrequencies, double* hessian, size_t nhessian);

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
