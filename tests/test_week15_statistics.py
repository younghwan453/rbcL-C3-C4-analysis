from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from week15_statistics import adjust, paired_summary, sister_deltas, summarize


class Week15StatisticsTests(unittest.TestCase):
    def test_welch_and_orientation(self):
        c3, c4 = [1, 2, 3, 3], [4, 5, 8]
        result = summarize(c3, c4)
        expected = stats.ttest_ind(c4, c3, equal_var=False)
        self.assertAlmostEqual(result["p_value"], expected.pvalue)
        self.assertAlmostEqual(result["ci95_low"], expected.confidence_interval().low)
        self.assertAlmostEqual(result["ci95_high"], expected.confidence_interval().high)
        reverse = summarize(c4, c3)
        self.assertAlmostEqual(result["hedges_g"], -reverse["hedges_g"])
        self.assertGreater(result["hedges_g"], 0)

    def test_constant_and_missing(self):
        self.assertEqual(summarize([1, 1], [1, 1])["status"], "both_groups_constant")
        self.assertEqual(summarize([1, np.nan], [2, 3])["status"], "insufficient_n")
        self.assertTrue(np.isnan(summarize([1, 1], [2, 2])["p_value"]))

    def test_bh_excludes_missing_and_partitions_families(self):
        data = pd.DataFrame({"family": ["a", "a", "a", "b"], "p_value": [.01, .03, np.nan, .04]})
        values = adjust(data, "family")["p_bh"]
        np.testing.assert_allclose(values, [.02, .03, np.nan, .04], equal_nan=True)

    def test_only_opposite_direct_sister_tips(self):
        traits = pd.DataFrame({"accepted_name": list("abcde"), "photosynthesis_type": ["C3", "C4", "C3", "C3", "C4"],
                               "gc_pct": [1, 2, 3, 4, 5], "gc3_pct": [0, 0, 0, 0, 0], "309I": [0, 1, 0, 0, 1]},
                              index=list("abcde"))
        with TemporaryDirectory() as directory:
            tree = Path(directory) / "tree.nwk"
            tree.write_text("((a,b),(c,d,e));", encoding="ascii")
            pairs = sister_deltas(tree, traits)
        self.assertEqual(set(pairs["unit"]), {"a|b"})
        results = paired_summary(pairs, pairs)
        tie = results[results["metric"].eq("gc3_pct")].iloc[0]
        self.assertEqual(tie["ties"], 1)
        self.assertTrue(np.isnan(tie["p_value"]))


if __name__ == "__main__":
    unittest.main()
