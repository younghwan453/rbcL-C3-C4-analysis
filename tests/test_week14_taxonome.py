import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from week14_taxonome import assign_types, map_archive


class TaxonomeTests(unittest.TestCase):
    def test_conservative_name_mapping_and_ranks(self):
        def item(parts, trait="C4", aliases=(), **flags):
            return {"name": {"nameparts": parts},
                    "info": {"Photosynthetic type": trait, **flags},
                    "othernames": [{"nameparts": alias} for alias in aliases]}

        entries = [
            item(["Vetustum", "alpha"], aliases=(["Novum", "alpha"],)),
            item(["Vetustum", "beta"], aliases=(["Novum", "beta"], ["Novum", "gamma"])),
            item(["Novum", "alpha", ["subsp.", "minus"]], trait="C3"),
            item(["Novum", "delta"], Hybrid="Species"),
            item(["Vetustum", "epsilon"], aliases=(["Novum", "beta"],)),
        ]
        aliases = {"vetustum alpha": {"1"}, "novum alpha": {"1"},
                   "novum beta": {"2"}, "novum gamma": {"3"}, "novum delta": {"4"}}
        with TemporaryDirectory() as folder:
            source = Path(folder) / "input.jsonlines"
            source.write_text("".join(json.dumps(row) + "\n" for row in entries), encoding="utf-8")
            audit, species, infra = map_archive(source, aliases)
        self.assertEqual([row["mapping"] for row in audit],
                         ["species_match", "ambiguous_wcvp", "infraspecific_only",
                          "flagged_historical_name", "historical_synonym_only_review"])
        row, = assign_types({"1": "Novum alpha"}, species, infra, {})
        self.assertEqual((row["status"], row["photosynthesis_type"]),
                         ("conflicting_infraspecific_evidence", "variable"))

    def test_reviewed_versus_archive_evidence(self):
        row = {"historical_name": "Novum alpha", "line": 4}
        args = ({"1": "Novum alpha"}, {"1": [(row, "C3")]}, {})
        match, = assign_types(*args, {"1": [{"type": "C3", "source": "Table 1"}]})
        clash, = assign_types(*args, {"1": [{"type": "C4", "source": "Table 1"}]})
        self.assertEqual(match["evidence_level"], "reviewed_species_evidence")
        self.assertEqual((clash["status"], clash["photosynthesis_type"]),
                         ("conflicting_reviewed_evidence", "unknown"))


if __name__ == "__main__":
    unittest.main()
