import unittest
from io import StringIO

from DockQ.DockQ import run_on_all_native_interfaces
from DockQ.parsers import PDBParser


class UndefinedInterfaceTests(unittest.TestCase):
    def test_unrelated_chain_returns_no_interface(self):
        def structure(second_residue):
            pdb = (
                "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n"
                f"ATOM      2  CA  {second_residue} B   1       3.000   0.000   0.000  1.00 20.00           C  \n"
                "END\n"
            )
            return PDBParser().get_structure("fixture", StringIO(pdb), [], False)

        results, total = run_on_all_native_interfaces(structure("GLY"), structure("ALA"))
        self.assertEqual(results, {})
        self.assertEqual(total, 0)
