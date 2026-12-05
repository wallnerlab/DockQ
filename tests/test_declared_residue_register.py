import unittest
from io import StringIO

from DockQ.DockQ import align_chains, format_alignment, get_aligned_residues
from DockQ.parsers import MMCIFParser


def chain_at(positions):
    cif = """data_register
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 polypeptide(L) AAAAAA
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
1 2 ALA
1 3 ALA
1 4 ALA
1 5 ALA
1 6 ALA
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
"""
    for row, position in enumerate(positions, 1):
        cif += f"ATOM {row} C CA . ALA A 1 {position} ? {position} 0 0 1 0 A {position} 1\n"
    return MMCIFParser().get_structure("register", StringIO(cif))["A"]


class DeclaredRegisterTests(unittest.TestCase):
    def test_repeated_residues_with_missing_coordinates(self):
        model = chain_at([1, 2, 3, 4, 5, 6])
        reference = chain_at([1, 2, 4, 5])
        alignment = format_alignment(align_chains(model, reference))
        aligned = get_aligned_residues(model, reference, tuple(alignment.values()))
        self.assertEqual([[residue.id[1] for residue in chain] for chain in aligned],
                         [[1, 2, 4, 5], [1, 2, 4, 5]])
