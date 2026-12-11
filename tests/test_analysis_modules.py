#!/usr/bin/env python3
"""Software checks for the sequence-analysis helpers added for the manuscript analyses.

The fixtures are small artificial sequences. They test code paths, not study
results; no study data are required to run them.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import antigenic_distance as ad  # noqa: E402
import antiviral_panel_screen as aps  # noqa: E402
import qc_contaminant_screen as qc  # noqa: E402
import reproduction_number as rn  # noqa: E402
import sequence_io as sio  # noqa: E402


class SequenceHelpers(unittest.TestCase):
    def test_translate_handles_gaps(self):
        self.assertEqual(sio.translate("ATGAAA"), "MK")
        self.assertEqual(sio.translate("ATG--A"), "MX")

    def test_distance_ignores_ambiguity(self):
        self.assertEqual(sio.nucleotide_distance("ACGT", "ACGA"), 1)
        self.assertEqual(sio.nucleotide_distance("ACNT", "ACGA"), 1)
        self.assertEqual(sio.codetermined_length("ACNT", "ACGA"), 3)


class AntigenicDistance(unittest.TestCase):
    def setUp(self):
        self.config = {"sites": {"a": [2, 3], "b": [5, 5]}}

    def test_site_positions(self):
        self.assertEqual(ad.site_positions(self.config), {2: "a", 3: "a", 5: "b"})

    def test_counts_only_scored_positions(self):
        records = {"ref": "MKQWE", "s1": "MRQWD", "s2": "MKQWX"}
        rows = ad.distances(records, "ref", ad.site_positions(self.config))
        by_name = {row["sequence"]: row for row in rows}
        self.assertEqual(by_name["s1"]["antigenic_distance"], 2)
        self.assertEqual(by_name["s1"]["scored_residues"], 3)
        self.assertEqual(by_name["s2"]["antigenic_distance"], 0)
        self.assertEqual(by_name["s2"]["scored_residues"], 2)


class PanelScreen(unittest.TestCase):
    def setUp(self):
        self.panel = {
            "positions": {"NA": [
                {"position": 2, "reference_residue": "K", "label": "NA_K2"},
                {"position": 4, "reference_residue": "W", "label": "NA_W4"},
            ]},
            "masked_neuraminidase_codons": [],
        }
        self.proteins = {"NA": {"ref": "MKQWE", "a": "MRQWE", "b": "MKQ-E", "c": "MKQWE"}}

    def test_reference_verification_detects_mismatch(self):
        bad = {"positions": {"NA": [{"position": 2, "reference_residue": "A", "label": "NA_A2"}]}}
        self.assertTrue(aps.verify_reference(bad, self.proteins, "ref"))
        self.assertFalse(aps.verify_reference(self.panel, self.proteins, "ref"))

    def test_calls_and_carriage(self):
        rows = aps.call_panel(self.panel, self.proteins, "ref", set())
        calls = {row["specimen"]: row for row in rows}
        self.assertEqual(calls["a"]["NA_K2"], "K2R")
        self.assertEqual(calls["b"]["NA_W4"], "unresolved")
        summary = {row["position"]: row for row in aps.carriage_summary(rows, self.panel)}
        self.assertEqual(summary["NA_K2"]["carriers"], 1)
        self.assertEqual(summary["NA_K2"]["scorable"], 3)
        self.assertEqual(summary["NA_W4"]["scorable"], 2)

    def test_wilson_interval_bounds_a_zero(self):
        low, high = aps.wilson_interval(0, 354)
        self.assertEqual(low, 0.0)
        self.assertLess(high, 0.02)


class ContaminantScreen(unittest.TestCase):
    def test_classifies_contaminant_and_chimera(self):
        reference = "A" * 400
        contaminant = "C" * 400
        clean = "A" * 400
        contaminated = "C" * 400
        chimera = "C" * 200 + "A" * 200
        records = {"ref": reference, "cont": contaminant, "clean": clean, "dirty": contaminated, "mixed": chimera}
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "aln.fasta"
            sio.write_fasta(records, path)
            rows = {r["sequence"]: r for r in qc.screen(path, "cont", "ref", threshold=10, window=100)}
        self.assertEqual(rows["clean"]["status"], "retained")
        self.assertEqual(rows["dirty"]["status"], "contaminant")
        self.assertEqual(rows["mixed"]["status"], "chimera")


class ReproductionNumber(unittest.TestCase):
    def test_chain_distribution_sums_to_one_below_unity(self):
        total = sum(
            __import__("math").exp(rn.log_chain_probability(j, 0.8, 0.5))
            for j in range(1, 400)
        )
        self.assertAlmostEqual(total, 1.0, places=2)

    def test_observed_distribution_is_normalised(self):
        distribution = rn.observed_size_distribution(0.8, 0.5, 0.05, max_chain=200)
        self.assertAlmostEqual(sum(distribution), 1.0, places=6)

    def test_estimate_is_subcritical_and_ordered(self):
        singletons = [1] * 150 + [2] * 5
        with_spread = [1] * 150 + [2] * 20 + [3] * 10 + [6] * 3
        r_low, _, _ = rn.grid_maximise(singletons, rho=0.05)
        r_high, _, _ = rn.grid_maximise(with_spread, rho=0.05)
        self.assertLessEqual(r_low, 0.99)
        self.assertLessEqual(r_high, 0.99)
        self.assertLess(r_low, r_high)


class PanelConfiguration(unittest.TestCase):
    def test_shipped_panel_has_thirty_eight_positions(self):
        panel = json.loads((ROOT / "config" / "antiviral_panel.json").read_text(encoding="utf-8"))
        counts = {segment: len(items) for segment, items in panel["positions"].items()}
        self.assertEqual(counts, {"NA": 34, "PA": 3, "PB1": 1})

    def test_shipped_antigenic_sites_total_fifty_eight(self):
        config = json.loads((ROOT / "config" / "antigenic_sites.json").read_text(encoding="utf-8"))
        self.assertEqual(len(ad.site_positions(config)), 58)


if __name__ == "__main__":
    unittest.main()
