#!/usr/bin/env python3
"""Focused checks for the bounded M1/M5 generator (run with unittest, not pytest)."""
import unittest
import importlib.util
from pathlib import Path

import run_m1m5 as m


VALIDATOR_PATH = Path(__file__).resolve().parents[1] / "validation" / "validate_m1m5.py"
spec = importlib.util.spec_from_file_location("validate_m1m5", VALIDATOR_PATH)
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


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


class AdversarialValidationTests(unittest.TestCase):
    def test_normalizations_separate_raw_penalty_from_perfect_match_denominator(self):
        rows = [
            {"aso_id": "F10", "length_nt": "10", "mismatch_count": "1",
             "fixed_register_ddg_kcal_mol": x} for x in ("2", "4")
        ] + [
            {"aso_id": "F18", "length_nt": "18", "mismatch_count": "1",
             "fixed_register_ddg_kcal_mol": x} for x in ("3", "5")
        ] + [
            {"aso_id": "F14", "length_nt": "14", "mismatch_count": "1",
             "fixed_register_ddg_kcal_mol": x} for x in ("2", "3")
        ]
        out = v.normalization_rows(rows, "fixed_register_ddg_kcal_mol",
                                   {"F10": -10.0, "F14": -15.0, "F18": -20.0}, "synthetic")
        by_metric = {row["metric"]: row for row in out}
        self.assertEqual(by_metric["mean_abs_ddg_kcal_mol"]["f10_over_f18"], 0.75)
        self.assertEqual(by_metric["mean_abs_ddg_per_aso_nt"]["f10_over_f18"], 1.35)
        self.assertAlmostEqual(by_metric["mean_abs_ddg_over_abs_perfect_dg"]["f10_over_f18"], 1.5)
        self.assertEqual(by_metric["denominator_only_amplification"]["f10_over_f18"], 2.0)

    def test_geometry_classification_distinguishes_kept_truncated_and_bulged(self):
        kept = {"length_nt": "4", "selected_aso_start_1b": "1", "selected_aso_end_1b": "4",
                "selected_target_start_1b": "1", "selected_target_end_1b": "4",
                "rnaduplex_reoptimized_structure_raw": "((.(&).)) 1,4 : 1,4 (-1.0)",
                "fixed_register_structure": "((.().))"}
        self.assertEqual(v.geometry_class(kept), "kept_register")
        truncated = dict(kept, selected_target_end_1b="3")
        self.assertEqual(v.geometry_class(truncated), "truncated")
        bulged = dict(kept, rnaduplex_reoptimized_structure_raw="((..&..)) 1,4 : 1,4 (-1.0)")
        self.assertEqual(v.geometry_class(bulged), "bulged_or_shifted")

    def test_python_fixed_structure_omits_sequence_strand_separator(self):
        aso, target = m.ASOS["F10"], m.TARGETS["F10"]
        structure = v.fixed_structure(aso, target, (), True)
        self.assertNotIn("&", structure)
        self.assertEqual(len(structure), len(aso) + len(target))
        self.assertLess(v.eval_structure(aso, target, structure, 37.0, 2), 0.0)


if __name__ == "__main__":
    unittest.main()
