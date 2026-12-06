import unittest
from io import StringIO

from DockQ.DockQ import run_on_all_native_interfaces
from DockQ.parsers import PDBParser


def structure(use_aliases, rotate=False, base_n=None):
    rows = []
    names = ("P", "O1P" if use_aliases else "OP1", "O2P" if use_aliases else "OP2")
    if base_n is not None:
        names += ("N",)
    for chain, name, atoms, x in (("A", "ALA", ("N", "CA", "C"), 0), ("B", "A", names, 3)):
        for atom, y, z in zip(atoms, [0, 1, 0, 1], [0, 0, 1, base_n]):
            element = atom[0]
            px, py = (3 - y, x - 3) if rotate else (x, y)
            rows.append(f"ATOM  {len(rows) + 1:5d} {atom:^4s} {name:>3s} {chain}{1:4d}    "
                        f"{px:8.3f}{py:8.3f}{z:8.3f}  1.00 20.00           {element}  ")
    return PDBParser().get_structure(f"fixture-{use_aliases}-{rotate}-{base_n}", StringIO("\n".join(rows) + "\nEND\n"), [], False)


class PhosphateAliasTests(unittest.TestCase):
    def test_legacy_names_preserve_rmsd(self):
        baseline, _ = run_on_all_native_interfaces(structure(False, rotate=True), structure(False))
        aliased, _ = run_on_all_native_interfaces(structure(True, rotate=True), structure(False))

        self.assertAlmostEqual(aliased["AB"]["iRMSD"], baseline["AB"]["iRMSD"])
        self.assertAlmostEqual(aliased["AB"]["LRMSD"], baseline["AB"]["LRMSD"])
        self.assertAlmostEqual(aliased["AB"]["DockQ"], 1.0)

    def test_nucleotide_base_is_excluded_from_fit(self):
        baseline, _ = run_on_all_native_interfaces(structure(False, base_n=0), structure(False, base_n=0))
        perturbed, _ = run_on_all_native_interfaces(structure(False, base_n=7), structure(False, base_n=0))

        self.assertAlmostEqual(perturbed["AB"]["iRMSD"], baseline["AB"]["iRMSD"])
        self.assertAlmostEqual(perturbed["AB"]["LRMSD"], baseline["AB"]["LRMSD"])
