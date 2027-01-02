import dusk_ctypes as dusk

atoms = [8, 1, 1]                                              # atomic numbers
angstrom = [0, 0, 0.117790, 0, 0.755453, -0.471161, 0, -0.755453, -0.471161]
bohr = [x * dusk.ANGSTROM for x in angstrom]                   # the library takes bohr

with dusk.Scf(dusk.load(), atoms, bohr, basis="def2-tzvp") as scf:
    r = scf.run("b3lyp", verbosity=0)
    print("E = %.6f hartree, converged: %d" % (r.energy, r.converged))
