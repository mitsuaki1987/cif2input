import pymatgen
from pymatgen.core.periodic_table import get_el_sp


def write_xsf(output_file, avec, pos):
    #
    with open(output_file, 'w') as f:
        print("CRYSTAL", file=f)
        print("PRIMVEC", file=f)
        for i in range(3):
            print("%.14f %.14f %.14f" % (avec[i][0],
                                         avec[i][1],
                                         avec[i][2]), file=f)
        print("PRIMCOORD", file=f)
        print("%d 1" % len(pos), file=f)
        for site, coord in zip(structure, structure.cart_coords):
            sp = site.specie.Z
            x, y, z = coord
            print("%d %20.14f %20.14f %20.14f" % (sp, x, y, z), file=f)