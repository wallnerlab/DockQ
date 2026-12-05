import unittest
from io import StringIO

from DockQ.parsers import MMCIFParser, PDBParser


class ZeroOccupancyTests(unittest.TestCase):
    def test_no_unobserved_atom(self):
        pdb = (
            "ATOM      1  CA  ALA A   1       1.000   1.000   1.000  1.00 20.00           C  \n"
            "ATOM      2  CB  ALA A   1       2.000   1.000   1.000  0.00 20.00           C  \n"
            "END\n"
        )
        cif = """data_occupancy
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 ? 1 1 1 1 20 A 1 1
ATOM 2 C CB . ALA A 1 ? 2 1 1 0 20 A 1 1
"""
        for parser, content in ((PDBParser(), pdb), (MMCIFParser(), cif)):
            with self.subTest(parser=type(parser).__name__):
                model = parser.get_structure("model", StringIO(content), chains=[], parse_hetatms=False)
                self.assertEqual([atom.id for atom in model.get_atoms()], ["CA"])
