import unittest
from io import StringIO

from DockQ.parsers import MMCIFParser


class PolymerRecordTests(unittest.TestCase):
    def test_modified_residue_is_polymer(self):
        cif = """data_modified_polymer
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
1 2 MSE
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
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
ATOM   1 C CA . ALA A 1 1 ? 0 0 0 1 0 A 1 1
HETATM 2 C CA . MSE A 1 2 ? 1 0 0 1 0 A 2 1
HETATM 3 C C1 . LIG B 2 . ? 2 0 0 1 0 B 1 1
"""
        model = MMCIFParser().get_structure("reference", StringIO(cif))

        self.assertEqual(model["A"].sequence, "AM")
        self.assertIsNone(model["A"].is_het)
        self.assertNotIn("B", model)
