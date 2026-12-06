import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from DockQ.DockQ import load_PDB, run_on_all_native_interfaces


def structure(second_chain_x):
    rows = ["""data_precision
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
_atom_site.pdbx_PDB_model_num"""]
    for chain, x in (("A", "95.000000"), ("B", second_chain_x)):
        for atom, y, z in (("N", 0, 0), ("CA", 1, 0), ("C", 0, 1)):
            rows.append(f"ATOM {len(rows)} {atom[0]} {atom} . ALA {chain} 1 ? {x} {y} {z} 1 0 {chain} 1 1")
    return "\n".join(rows) + "\n"


class ContactPrecisionTests(unittest.TestCase):
    def test_strict_contact_cutoff(self):
        with TemporaryDirectory() as directory:
            for x, expected_contacts in (("99.999999", 1), ("100.000000", 0), ("100.000001", 0)):
                with self.subTest(x=x):
                    path = Path(directory, x + ".cif")
                    path.write_text(structure(x))
                    model = load_PDB(str(path))
                    result, _ = run_on_all_native_interfaces(model, model)
                    if expected_contacts:
                        self.assertEqual(result["AB"]["nat_total"], expected_contacts)
                        self.assertEqual(result["AB"]["fnat"], 1.0)
                    else:
                        self.assertEqual(result, {})
