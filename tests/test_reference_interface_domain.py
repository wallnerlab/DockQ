import unittest
from io import StringIO

import numpy as np

from DockQ.DockQ import run_on_all_native_interfaces
from DockQ.parsers import PDBParser


BACKBONE = {"N": (0, .5, 0), "CA": (.5, 0, 0), "C": (0, 0, .5), "O": (0, 0, 0)}
RESIDUES = {
    ("A", 1): ("ALA", (0, 0, 0)),
    ("A", 2): ("GLY", (0, 20, 0)),
    ("A", 3): ("SER", (0, 40, 0)),
    ("B", 1): ("ALA", (3, 0, 0)),
    ("B", 2): ("GLY", (3, 20, 0)),
    ("B", 3): ("SER", (3, 60, 0)),
}


def structure(name, omitted=(), moved=None):
    rows = []
    for (chain, position), (residue, origin) in RESIDUES.items():
        if (chain, position) in omitted:
            continue
        z_shift = (moved or {}).get((chain, position), 0)
        for atom, delta in BACKBONE.items():
            x, y, z = np.array(origin) + delta
            rows.append(
                f"ATOM  {len(rows) + 1:5d} {atom:^4s} {residue} {chain}{position:4d}    "
                f"{x:8.3f}{y:8.3f}{z + z_shift:8.3f}  1.00 20.00           {atom[0]}  "
            )
    return PDBParser(QUIET=True).get_structure(name, StringIO("\n".join(rows)), [], False)


class ReferenceInterfaceTests(unittest.TestCase):
    def test_missing_partner_preserves_native_interface(self):
        reference = structure("reference")
        model = structure("model", omitted={("B", 2)}, moved={("A", 2): 12, ("A", 3): 71})

        # The two native contacts are A:1–B:1 and A:2–B:2, both separated
        # by 3 Å. B:2 is absent from the model, while A:3 remains noninterface.
        native = np.concatenate([
            np.array(list(BACKBONE.values())) + RESIDUES[site][1]
            for site in (("A", 1), ("A", 2), ("B", 1))
        ])
        proposed = native.copy()
        proposed[4:8, 2] += 12
        p = proposed - proposed.mean(axis=0)
        q = native - native.mean(axis=0)
        u, _, vh = np.linalg.svd(p.T @ q)
        u[:, -1] *= np.linalg.det(u @ vh)
        expected = np.sqrt(np.mean(np.sum(np.square(p @ u @ vh - q), axis=1)))

        for peptide_mode in (False, True):
            with self.subTest(capri_peptide=peptide_mode):
                results, _ = run_on_all_native_interfaces(model, reference, capri_peptide=peptide_mode)
                self.assertAlmostEqual(results["AB"]["iRMSD"], expected, places=5)
                self.assertEqual(results["AB"]["fnat"], 0.5)

    def test_no_observed_native_interface_pairs(self):
        reference = structure("reference")
        omitted = {(chain, position) for chain in "AB" for position in (1, 2)}
        model = structure("noninterface_only", omitted=omitted)

        for peptide_mode in (False, True):
            with self.subTest(capri_peptide=peptide_mode):
                results, _ = run_on_all_native_interfaces(model, reference, capri_peptide=peptide_mode)
                self.assertEqual(results, {})
