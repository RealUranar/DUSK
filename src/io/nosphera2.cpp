#include "dusk/nosphera2.hpp"

#include <stdexcept>
#include <string>

namespace dusk::nosphera2 {

Options to_options(const Settings& s, std::vector<std::string>* notes) {
  auto note = [&](std::string n) {
    if (notes) notes->push_back(std::move(n));
  };
  Options o;
  o.verbosity = 0;
  // NoSpherA2's five criteria with its own measures (norm of the orbital gradient, AO-basis commutator)
  o.convergence = {s.quant_diff, s.max_diis_error, s.gradient, s.RMSP_diff, s.MaxP_diff, true, true};
  o.max_iterations = s.max_scf_iterations;
  o.reference = s.spin == Spin::RHF ? Reference::Restricted : s.spin == Spin::UHF ? Reference::Unrestricted : Reference::RestrictedOpen;
  if (s.spin == Spin::ROHF) note("rohf: HIGHLY EXPERIMENTAL, DO NOT USE YET (Reference::RestrictedOpen, see src/scf/rohf.hpp)");

  // the ladder Roothaan < DIIS < SOSCF < TRAH, a method switched off giving its place to the next lower one
  o.diis_size = s.use_diis ? s.diis_size : 1;
  if (!s.use_diis) note("nodiis: a one-vector DIIS, i.e. Roothaan steps, each shortened to the minimum of the energy's quadratic model");
  o.soscf = s.use_soscf;
  o.second_order = s.use_trah ? SecondOrder::Auto : SecondOrder::Off;
  if (!s.use_soscf && s.use_trah) o.second_order_start = o.soscf_start;  // nososcf: TRAH takes SOSCF's place
  o.warm_start_second_order = s.use_trah;  // a warm start goes straight to TRAH (SOSCF under notrah: not in DUSK)
  o.rescues = 3;
  o.confirm_convergence = true;
  o.stability_check = s.stability_check;
  o.broken_symmetry = s.broken_symmetry;
  o.check_hessian = s.check_hessian;

  // damping and level shift, each until the DIIS error is below its stop value
  o.damping = s.method_apply_damping ? s.alpha_damp : 0.0;
  o.damping_off = s.diis_stop_damping;
  o.level_shift = s.method_apply_shift ? s.level_shift : 0.0;
  o.level_shift_off = s.diis_stop_shift;
  if (!(o.damping >= 0 && o.damping < 1)) throw std::invalid_argument("nosphera2: damp must be in [0, 1)");
  if (o.damping > 0)
    note("damp: held at " + std::to_string(o.damping) + " until the DIIS error is below diis_damping (NoSpherA2 also eases it "
         "as the energy change falls tenfold)");
  if (o.damping == 0) note("no damping set (fast_conv or damp 0): DUSK's dynamic damping on energy rises takes its place");

  // a full Fock rebuild every 8 iterations or once the DIIS error has fallen tenfold, as NoSpherA2 and occ do
  o.incremental_fock = s.incremental;
  o.full_rebuild_every = 8;
  o.full_rebuild_drop = 10;

  // read_eri / save_eri: DUSK's own file beside occ's (formats differ, neither overwrites the other): it is read when it
  // holds this basis and geometry, else built and written
  const std::filesystem::path& eri = s.eri_save_path.empty() ? s.eri_read_path : s.eri_save_path;
  if (!eri.empty()) {
    o.eri_file = eri.string() + ".dusk";
    note("read_eri/save_eri: DUSK's integral file is " + o.eri_file + " (bite's format, built when it does not fit)");
  }
  if (!s.guess_basis_name.empty()) o.guess = Guess::SmallBasis, o.guess_basis = s.guess_basis_name;
  if (!s.hessian_df_basis_name.empty())
    note("hessian_df_basis " + s.hessian_df_basis_name + ": not supported, the Hessian products use the J/K method of the iterations");
  return o;
}

Molecule molecule(const Input& in) {
  Molecule m;
  m.atoms = in.atoms;
  m.charge = in.settings.charge;
  m.multiplicity = in.settings.multiplicity;
  return m;
}

namespace {

bite::Basis make(const std::vector<bite::Atom>& atoms, const bite::BasisSet& set, const char* what) {
  for (const bite::Atom& a : atoms)
    if (!set.has_element(a.Z))
      throw std::invalid_argument(std::string("nosphera2: the ") + what + " has no shells for element Z = " + std::to_string(a.Z));
  return bite::make_basis(atoms, set, bite::Angular::Spherical, bite::Normalization::Unit);
}

}  // namespace

SCF make_scf(const Input& in, std::vector<std::string>* notes) {
  if (in.atoms.empty()) throw std::invalid_argument("nosphera2: no atoms");
  Options o = to_options(in.settings, notes);
  o.method = in.method;
  o.threads = in.threads;
  if (in.integral_threshold > 0) o.integral_threshold = in.integral_threshold;
  if (in.memory_mb > 0) o.memory_mb = in.memory_mb;
  if (in.df_basis) o.jk = JKMethod::RI;
  if (in.guess_basis) o.guess = Guess::SmallBasis;
  SCF scf(molecule(in), make(in.atoms, in.basis, "orbital basis"), o);
  if (!in.ecp.elements().empty()) scf.set_ecp(bite::make_ecp(in.atoms, in.ecp));
  if (in.df_basis) scf.set_aux_basis(make(in.atoms, *in.df_basis, "df_basis"));
  if (in.guess_basis) scf.set_guess_basis(make(in.atoms, *in.guess_basis, "guess_basis"));
  if (in.start) scf.set_guess(*in.start);
  return scf;
}

}  // namespace dusk::nosphera2
