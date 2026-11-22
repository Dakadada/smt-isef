#!/usr/bin/env python3
"""Focused checks for the bounded M1/M5 generator (run with unittest, not pytest)."""
import unittest

import run_m1m5 as m


class FixedRegisterTests(unittest.TestCase):
    def test_noncanonical_edit_leaves_both_registered_bases_unpaired(self):
        structure, modes = m.fixed_register_structure("AUAAUGCUGG", "ACAGCAUUAU", (1,))
        self.assertEqual(structure, "(((((((((..)))))))))")
        self.assertEqual(modes, ("terminal_unpaired",))

    def test_internal_noncanonical_edit_is_symmetric_1x1(self):
        structure, modes = m.fixed_register_structure("AUAAUGCUGG", "CCAGAAUUAU", (5,))
        self.assertEqual(modes, ("internal_1x1",))
        self.assertEqual(structure.count("."), 2)

    def test_gu_edit_stays_paired_in_the_intended_register(self):
        structure, modes = m.fixed_register_structure("AUAAUGCUGG", "UCAGCAUUAU", (1,))
        self.assertEqual(structure, "(((((((((())))))))))")
        self.assertEqual(modes, ("GU_paired",))

    def test_fixed_perfect_energy_matches_rnaduplex_for_full_complement(self):
        aso, target = m.ASOS["F10"], m.TARGETS["F10"]
        optimized, _ = m.run_duplex(aso, target, m.PRIMARY_TEMP, m.REFERENCE_SALT)
        fixed, structure, modes = m.eval_fixed_register(aso, target, ())
        self.assertAlmostEqual(fixed, optimized, places=5)
        self.assertEqual(structure, "(((((((((())))))))))")
        self.assertEqual(modes, ())


class EnsembleCompositionTests(unittest.TestCase):
    def test_singles_only_is_composition_matched_across_lengths(self):
        rows = [
            {"aso_id": aso_id, "mismatch_count": count,
             "rnaduplex_reoptimized_dg_kcal_mol": str(-10.0 + count)}
            for aso_id in m.ASOS for count in (1, 1, 1, 2)
        ]
        selected = m.select_ensemble(rows, "singles_only")
        self.assertEqual({aso_id: len(values) for aso_id, values in selected.items()},
                         {"F18": 3, "F14": 3, "F10": 3})


if __name__ == "__main__":
    unittest.main()
