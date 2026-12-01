from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from week14_align import project_codons, residue_profile
from week14_screen import source_identity


class Week14ScreenTests(unittest.TestCase):
    def test_no_heuristic_names_and_no_ambiguous_matches(self):
        aliases = {"genus alpha": {"1"}, "genus beta": {"1", "2"}}
        self.assertEqual(source_identity("Genus alpha", aliases), ("1", "source_name_matched"))
        self.assertEqual(source_identity("Genus alpha subsp. second", aliases),
                         ("", "unmatched_source_name"))
        self.assertEqual(source_identity("Genus beta", aliases), ("", "ambiguous_source_name"))

    def test_codon_mapping_preserves_frame_and_rejects_bad_alignment(self):
        self.assertEqual(project_codons("M-E", "ATGGAATAA", 11), "ATG---GAA")
        with self.assertRaisesRegex(ValueError, "does not match"):
            project_codons("M-D", "ATGGAATAA", 11)

    def test_reference_gap_does_not_advance_position(self):
        rows = list(residue_profile({"1": "M-E", "2": "MQD"},
                    {"1": {"photosynthesis_type": "C3"}, "2": {"photosynthesis_type": "C4"}}, "M-E"))
        self.assertEqual([row["reference_position"] for row in rows], [1, "", 2])
        self.assertEqual(rows[1]["c3_gaps"], 1)
        self.assertEqual(rows[2]["c4_residue_counts"], "D:1")


if __name__ == "__main__":
    unittest.main()
