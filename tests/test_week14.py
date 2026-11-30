"""14주차 매칭, 배치 재개 및 실제 GenBank 파일 연결을 검증한다."""

import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from week14_match import evidence_index, resolve, wcvp_index
from week14_ncbi import QUERIES, audit, genbank_records, run_collection


TABLE1 = ROOT / "week14" / "osborne_table1_evidence.csv"


class MatchTest(unittest.TestCase):
    def test_table1_precedence_and_genus_transfer(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "wcvp_names.csv"
            # 구문 검증용 최소 행이다. 실제 WCVP v16 파일은 별도 확인한다.
            path.write_text(
                "plant_name_id|accepted_plant_name_id|taxon_rank|taxon_status|family|genus|species|genus_hybrid|species_hybrid\n"
                "1||Species|Accepted|Poaceae|Pratochloa|walteri||\n"
                "2|1|Species|Synonym|Poaceae|Eragrostis|walteri||\n"
                "3||Species|Accepted|Poaceae|Alloteropsis|semialata||\n"
                "4||Species|Accepted|Poaceae|Aristida|longifolia||\n"
                "5||Species|Accepted|Poaceae|Aristida|adscensionis||\n"
                "6||Species|Accepted|Poaceae|Dichanthelium|acuminatum||\n"
                "7|6|Species|Synonym|Poaceae|Panicum|acuminatum||\n",
                encoding="utf-8",
            )
            rules = path.with_name("rules.csv")
            rules.write_text("name,level,type,source\nAristida,genus,C4,Table 1 other species\n"
                             "Dichanthelium,genus,C3,unit test rule\n", encoding="utf-8")
            names, aliases, genera = wcvp_index(path)
            species, genus, _ = evidence_index([TABLE1, rules], aliases)
            rows = {row["wcvp_id"]: row for row in resolve(names, genera, species, genus, True)}
            self.assertEqual(rows["1"]["photosynthesis_type"], "C3")
            self.assertEqual(rows["1"]["evidence_names"], "Eragrostis walteri")
            self.assertEqual(rows["3"]["photosynthesis_type"], "variable")
            self.assertEqual(rows["4"]["photosynthesis_type"], "C3")
            self.assertEqual(rows["5"]["evidence_level"], "genus_inferred")
            self.assertEqual(rows["6"]["photosynthesis_type"], "unknown")
            closed = {row["wcvp_id"]: row for row in resolve(names, genera, species, genus, False)}
            self.assertEqual(closed["5"]["photosynthesis_type"], "unknown")


class BatchTest(unittest.TestCase):
    def test_actual_plastome_and_non_grass_and_truncated_reply(self):
        maize = (ROOT / "data/raw/NC_001666.2.gb").read_bytes()
        outgroup = (ROOT / "data/raw/NC_000932.1.gb").read_bytes()
        accepted, rejected = list(audit(genbank_records(maize + outgroup)))
        self.assertEqual(accepted["cds_length"], 1431)
        self.assertEqual(rejected["reason"], "source lineage lacks Poaceae")
        with self.assertRaisesRegex(ValueError, "truncated"):
            list(genbank_records(maize[:-6]))

    def test_cached_batch_resume_and_corruption_recovery(self):
        accession = "NC_001666.2"
        maize = (ROOT / f"data/raw/{accession}.gb").read_bytes()
        with TemporaryDirectory() as folder, patch("week14_ncbi.EntrezClient") as factory, patch("builtins.print"):
            output = Path(folder)
            client = factory.return_value
            client.search.side_effect = lambda query, limit, history: {
                "count": "1", "querytranslation": query, "idlist": [accession] if limit else [],
            }
            client.genbank.return_value = maize
            run_collection("pilot", output, 1)
            self.assertEqual(client.search.call_count, len(QUERIES))
            client.genbank.assert_called_once_with([accession])
            client.reset_mock()
            run_collection("pilot", output, 1)
            client.search.assert_not_called()
            client.genbank.assert_not_called()
            cache = output / "genbank/0000000.gb.gz"
            cache.write_bytes(b"corrupt")
            run_collection("pilot", output, 1)
            client.genbank.assert_called_once_with([accession])
            self.assertEqual(gzip.decompress(cache.read_bytes()), maize)


if __name__ == "__main__":
    unittest.main()
