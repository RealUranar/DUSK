import sys
import dusk_ctypes as dusk

Z = {"H": 1, "C": 6, "N": 7, "O": 8}
lines = [l.split() for l in open(sys.argv[1]).readlines()[2:] if l.strip()]
atoms = [Z[l[0]] for l in lines]
xyz = [float(x) * dusk.ANGSTROM for l in lines for x in l[1:4]]
lib = dusk.load()
setup = dict(basis="def2-svp", aux="def2-universal-jkfit")
tight = dict(conv_energy=1e-9, conv_commutator=1e-7, conv_gradient=1e-6, verbosity=0)

with dusk.Scf(lib, atoms, xyz, **setup) as scf:                # the minimum
    scf.run("b3lyp", **tight)
    r, xyz = scf.optimize()
    print("converged: %d, E = %.5f hartree" % (r.converged, r.energy))
with dusk.Scf(lib, atoms, xyz, **setup) as scf:                # the vibrations there
    scf.run("b3lyp", **tight)
    f, wavenumbers, _ = scf.frequencies(method=dusk.FREQ_ANALYTIC)
    print("imaginary modes: %d, G = %.5f hartree" % (f.imaginary, f.g))
    print("lowest: %.0f cm^-1" % wavenumbers[0])
