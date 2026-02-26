from libcasm.xtal import structures
from casm.tools.shared import ase_utils


def test_make_ase_atoms_va():
    test_structure = structures.BCC(r=1, atom_type="Va")
    ase_utils.make_ase_atoms(test_structure)
