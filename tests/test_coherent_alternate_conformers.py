import unittest
from io import StringIO

from DockQ.parsers import MMCIFParser


class AlternateConformerTests(unittest.TestCase):
    def test_residue_geometry_and_sequence(self):
        cif = """data_conformers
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
ATOM 1 C CA A MET A 1 ? 4 0 0 .60 0 A 1 1
ATOM 2 C CA B MSE A 1 ? 8 0 0 .40 0 A 1 1
ATOM 3 N N . ALA A 2 ? 0 1 0 1.0 0 A 2 1
ATOM 4 C CA A ALA A 2 ? 4 1 0 .90 0 A 2 1
ATOM 5 C CB A ALA A 2 ? 4 2 0 .40 0 A 2 1
ATOM 6 C CA B ALA A 2 ? 8 1 0 .10 0 A 2 1
ATOM 7 C CB B ALA A 2 ? 8 2 0 .60 0 A 2 1
"""
        model = MMCIFParser().get_structure("reference", StringIO(cif))
        chain = model["A"]

        self.assertEqual(chain.sequence, "MA")
        self.assertEqual(chain[1].resname, "MET")
        self.assertEqual({atom.id: float(atom.coord[0]) for atom in chain[2]},
                         {"N": 0, "CA": 4, "CB": 4})
