import json
import subprocess
import sys
import unittest
from pathlib import Path

from peptide_molarity import calculate_reconstitution, split_blend_components


class TestPeptideMolarity(unittest.TestCase):
    def test_tirzepatide_free_base_vs_net_peptide(self) -> None:
        free = calculate_reconstitution(vial_mg=10.0, diluent_ml=2.0, mw=4813.52, net_peptide_pct=100.0, target_mcg=2500.0)
        self.assertEqual(free.concentration_mg_per_ml, 5.0)
        self.assertEqual(free.u100_units, 50.0)
        self.assertAlmostEqual(free.molarity_um or 0.0, 1038.74, places=2)

        acetate_adjusted = calculate_reconstitution(vial_mg=10.0, diluent_ml=2.0, mw=4813.52, net_peptide_pct=88.0, target_mcg=2500.0)
        self.assertEqual(acetate_adjusted.effective_peptide_mg, 8.8)
        self.assertEqual(acetate_adjusted.concentration_mg_per_ml, 4.4)
        self.assertAlmostEqual(acetate_adjusted.u100_units or 0.0, 56.82, places=2)

    def test_measured_quantitative_vial_mass(self) -> None:
        measured = calculate_reconstitution(vial_mg=10.92, diluent_ml=2.0, mw=1419.54, target_mcg=250.0)
        self.assertEqual(measured.concentration_mg_per_ml, 5.46)
        self.assertAlmostEqual(measured.draw_volume_ml or 0.0, 0.0458, places=4)

    def test_blend_component_split(self) -> None:
        rows = split_blend_components(
            [("BPC-157", 5.0, 1419.54), ("TB-500", 5.0, 4963.50)],
            diluent_ml=2.0,
        )
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["concentration_mg_per_ml"], 2.5)
        self.assertNotEqual(rows[0]["molarity_um"], rows[1]["molarity_um"])

    def test_cli_json_output(self) -> None:
        script = Path(__file__).with_name("peptide_molarity.py")
        out = subprocess.check_output(
            [sys.executable, str(script), "--preset", "tirzepatide", "--vial-mg", "10", "--diluent-ml", "2", "--net-pct", "90", "--json"],
            text=True,
        )
        data = json.loads(out)
        self.assertEqual(data["concentration_mg_per_ml"], 4.5)


if __name__ == "__main__":
    unittest.main()
