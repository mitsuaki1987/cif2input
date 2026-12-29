#!/usr/bin/python3
"""
Extract relaxed structures from pw.x (vc-)relax outputs and save new ones as XSF.

Usage:
    python3 rx2data.py OUTPUT [OUTPUT ...]

    Typically run from a parent directory over many calculations:
    $ python3 ~/program/cif2input/rx2data.py */rx.out

For each OUTPUT file:
  1. If it contains the block between "Begin final coordinates" and
     "End final coordinates" (i.e. the relaxation converged), read
     "CELL_PARAMETERS (angstrom)" and "ATOMIC_POSITIONS (crystal)" from it.
     Otherwise print "Not converged." and skip the file.
  2. Compare the structure with every *.xsf in the current directory using
     pymatgen's StructureMatcher(scale=False) with its default tolerances.
     If one matches, print "Same as <file>.xsf" and write nothing.
  3. If none matches, write it to an XSF file whose name is OUTPUT with all
     "/" removed and the last 6 characters (e.g. "rx.out") dropped:
     "AgAl-1/rx.out" -> "AgAl-1.xsf".

Notes:
  - The output name assumes the "<directory>/rx.out" form. Passing "rx.out"
    from inside the calculation directory gives ".xsf" (a hidden file, which
    the *.xsf comparison does not see).
  - StructureMatcher's default tolerances are loose: a lattice scaled by up to
    about 10 % counts as the same structure. The script therefore detects a
    change of structure (e.g. a phase transition), not a small relaxation.
    cif2input.py writes the initial structure to new.xsf, so delete new.xsf
    first if the relaxed structure should be written even when it is close
    to the initial one.
  - Only Angstrom cell parameters and crystal coordinates are read (the units
    that cif2input.py writes).
  - Species must be plain element symbols. Labels such as "Mn1", "Mn2" (used
    for antiferromagnetic or other magnetic orderings) make pymatgen raise
    ValueError.
"""
import sys
import glob
import pymatgen
from pymatgen.analysis.structure_matcher import StructureMatcher
import numpy


def main():
    matcher = StructureMatcher(scale=False)
    args = sys.argv
    #
    # Read All files specified as command-line arguments
    #
    for ifile in range(len(args)-1):
        rx_file = args[ifile+1]
        print("Reading "+rx_file+" ... ", end="")
        #
        # PyMatGen structure from CIF file
        #
        with open(rx_file) as f:
            lines = f.readlines()
            if "Begin final coordinates\n" in lines:
                #
                # Parse from QE output
                #
                start = lines.index("Begin final coordinates\n")
                end = lines.index("End final coordinates\n")
                start_cell = lines[start:end].index("CELL_PARAMETERS (angstrom)\n") + start
                start_atom = lines[start:end].index("ATOMIC_POSITIONS (crystal)\n") + start
                #
                # Cell parameter
                #   avec[0,0:3] = a0
                #   avec[1,0:3] = a1
                #   avec[2,0:3] = a2
                #
                avec = numpy.array([lines[start_cell+1].strip().split(),
                                    lines[start_cell+2].strip().split(),
                                    lines[start_cell+3].strip().split()], numpy.float64)
                #
                natom = end - 1 - start_atom
                atom = numpy.zeros(natom, numpy.int_)
                pos = numpy.zeros((natom, 3), numpy.float64)
                iatom = 0
                for atom_pos in lines[start_atom+1:end]:
                    atom[iatom] = pymatgen.core.Element(atom_pos.strip().split()[0]).number
                    pos[iatom, 0:3] = numpy.array(atom_pos.strip().split()[1:4], numpy.float64)
                    iatom += 1
                #
                # PyMatGen structure
                #
                structure2 = pymatgen.core.Structure(avec, atom, pos)
                #
                # This structure is the same or not as the known structures
                #
                known = False
                for xsf_file in glob.glob("*.xsf"):
                    known_structure = pymatgen.core.Structure.from_file(xsf_file)
                    if matcher.fit(structure2, known_structure):
                        print("Same as " + xsf_file)
                        known = True
                        break
                #
                # If it is new structure, save it as XSF
                #
                if not known:
                    #
                    xsf_file = rx_file.replace("/", "")[:-6] + ".xsf"
                    print("Write to " + xsf_file)
                    structure2.to(fmt="xsf", filename=xsf_file)
            else:
                print("Not converged.")


main()
