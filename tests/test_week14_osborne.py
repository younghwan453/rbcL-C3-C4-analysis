"""Osborne 파서 및 확장 분석의 정규화·분류·서열 검증."""

from collections import defaultdict
from pathlib import Path
import sys
import unittest

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from week12_gc import nucleotide_metrics
from week14_align import project_codons
from week14_expanded_cache import large_source_quality
from week14_osborne_analyze import rank_accessions
from week14_osborne_population import Names, classify
from week14_osborne_sources import workbook_table
from week14_osborne_targeted import identify
from week14_reference_sites import alignment_positions
from week14_screen import rows


OUT = ROOT / "week14/results/expanded_osborne"
SOURCE = ROOT / "week14/cache/sources"
GENUS = [{"normalized_type": "C3"}]


class ClassificationTests(unittest.TestCase):
    @staticmethod
    def evidence(trait, level="species_literature"):
        return {"type": trait, "level": level, "source": "test"}

    def test_species_over_genus(self):
        self.assertEqual(classify([self.evidence("C4")], GENUS, "C3")[:2], ("C4", "species_literature"))

    def test_unknown_over_genus(self):
        self.assertEqual(classify([self.evidence("unknown", "unresolved")], GENUS, "C3")[:2],
                         ("unknown", "unresolved"))

    def test_mixed_genus_with_and_without_exception(self):
        genus = [{"normalized_type": "mixed"}]
        self.assertEqual(classify([], genus, "C3")[0], "unknown")
        self.assertEqual(classify([self.evidence("intermediate")], genus, "C3")[0], "intermediate")

    def test_variable_species(self):
        self.assertEqual(classify([self.evidence("variable"), self.evidence("C4")], GENUS, "C3")[0], "variable")

    def test_conflicting_direct_evidence(self):
        self.assertEqual(classify([self.evidence("C4"), self.evidence("C3")], GENUS, "C3")[0], "conflict")

    def test_isotope_does_not_overwrite_intermediate(self):
        isotope = self.evidence("C3", "species_direct_measurement") | {"isotope_only": True}
        self.assertEqual(classify([isotope, self.evidence("intermediate")], GENUS, "C3")[0], "intermediate")

    def test_taxonomic_inference_stays_separate(self):
        evidence = self.evidence("C3", "species_taxonomic_inference")
        self.assertEqual(classify([evidence], GENUS, "C3")[:2], ("C3", "species_taxonomic_inference"))

    def test_authority_resolves_historical_synonym_homonym(self):
        index = Names.__new__(Names)
        index.index = {"oldgenus alpha": [("1", "synonym", "a"), ("2", "synonym", "b")]}
        index.aliases = {"oldgenus alpha": {"1", "2"}}
        self.assertEqual(index.match("Oldgenus alpha", "A.")[:2], ("1", "synonym_exact_authority"))
        self.assertEqual(index.match("Oldgenus alpha")[0], "")

    def test_ncbi_ancestor_can_link_infraspecific_record(self):
        class Taxonomy:
            aliases = defaultdict(set, {"genus alpha": {"1"}})

        self.assertEqual(identify({"record_organism": "Genus alpha subsp. beta", "record_taxonomy_id": "12"},
                                  Taxonomy, {"12": {"species_name": "Genus alpha"}}),
                         ("1", "ncbi_species_ancestor"))

    def test_duplicate_accession_and_representative(self):
        record = {"nucleotide_accession": "AA100001.1", "source_quality": "3"}
        refseq = {"nucleotide_accession": "NC_123456.1", "source_quality": "0"}
        self.assertEqual(rank_accessions([record, refseq, record]), [refseq, record])

    def test_large_verified_plastid_cds_vs_mitochondrial_source(self):
        self.assertEqual(large_source_quality("OZ123456.1", "plastid:chloroplast"), 3)
        self.assertEqual(large_source_quality("NC_123456.1", "plastid:chloroplast"), 2)
        self.assertEqual(large_source_quality("OZ123456.1", "mitochondrion"), 4)

    def test_translation_gc_and_gap_projection(self):
        dna = "ATGGCCTAA"
        aa = str(Seq(dna).translate(table=11, cds=True))
        self.assertEqual(aa, "MA")
        self.assertEqual(nucleotide_metrics(dna, 11)["gc_pct"], 100 * (dna[:-3].count("C") + dna[:-3].count("G")) / 6)
        self.assertEqual(project_codons("M-A", dna, 11), "ATG---GCC")
        with self.assertRaises(ValueError):
            project_codons("M-T", dna, 11)


class ActualDataTests(unittest.TestCase):
    def source(self, suffix):
        found = list(SOURCE.glob(f"*tables{suffix}.xls"))
        if not found:
            self.skipTest(f"Local Osborne Table S{suffix} unavailable")
        return found[0]

    def outputs(self, filename):
        path = OUT / filename
        if not path.is_file():
            self.skipTest(f"{filename} unavailable")
        return rows(path)

    def test_real_s2_continuation(self):
        records, _, dimensions = workbook_table(self.source(2), 2)
        self.assertEqual((dimensions["worksheet"], dimensions["rows"], dimensions["columns"]), ("Sheet1", 50, 5))
        self.assertEqual(len({r["historical_name"] for r in records}), 43)
        self.assertEqual(sum(r["continuation"] for r in records), 2)

    def test_real_s3_worksheet_mismatch(self):
        records, _, dimensions = workbook_table(self.source(3), 3)
        self.assertEqual((dimensions["worksheet"], dimensions["rows"], dimensions["columns"]), ("Table S1", 716, 5))
        self.assertEqual(len(records), 708)
        self.assertTrue(all(r["genus"] for r in records))

    def test_real_s4_evidence_levels(self):
        records, _, dimensions = workbook_table(self.source(4), 4)
        self.assertEqual((dimensions["worksheet"], dimensions["rows"], dimensions["columns"]), ("Table S2", 467, 7))
        self.assertEqual(len(records), 463)
        level = {r["historical_name"]: r["evidence_level"] for r in records}
        self.assertEqual(level["Panicum hirstii"], "species_taxonomic_inference")
        self.assertEqual(level["Panicum acrotrichum"], "species_direct_measurement")
        self.assertEqual(level["Panicum aciculare"], "species_literature")

    def test_population_and_exclusions_reconcile(self):
        coverage = self.outputs("species_coverage.csv")
        excluded = self.outputs("excluded_species.csv")
        metrics = self.outputs("species_metrics.csv")
        self.assertEqual(len({r["historical_id"] for r in coverage}), len(coverage))
        self.assertEqual({r["historical_id"] for r in excluded},
                         {r["historical_id"] for r in coverage if r["eligible_dataset_b"] == "False"})
        self.assertEqual({r["wcvp_id"] for r in metrics},
                         {r["wcvp_id"] for r in coverage if r["eligible_dataset_b"] == "True"})
        self.assertTrue(all(r["search_status"] == "completed" for r in coverage
                            if r["sequence_status"] == "sequence_not_found"))

    def test_old_and_new_id_sets(self):
        original = rows(ROOT / "week14/results/provisional/provisional_species_metrics.csv")
        new = self.outputs("species_metrics.csv")
        added = self.outputs("added_species.csv")
        removed = self.outputs("removed_species.csv")
        sets = [{r["wcvp_id"] for r in table} for table in [original, new, added, removed]]
        self.assertEqual(sets[1] - sets[0], sets[2])
        self.assertEqual(sets[0] - sets[1], sets[3])

    def test_reference_positions_and_aligned_coordinates(self):
        mappings = self.outputs("reference_position_map.csv")
        spinach = SeqIO.read(SOURCE / "NP_054944.1.fasta", "fasta")
        metrics = self.outputs("species_metrics.csv")
        maize, = [r for r in metrics if r["accepted_name"] == "Zea mays"]
        with (OUT / "aligned_protein.fasta").open(encoding="utf-8") as handle:
            seqs = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
        comparison = alignment_positions(str(spinach.seq), str(seqs[maize["wcvp_id"]].seq))
        for row in mappings:
            position = int(row["spinach_position"])
            self.assertEqual(row["spinach_residue"], spinach.seq[position - 1])
            self.assertEqual(comparison[position], (int(row["maize_position"]), int(row["alignment_column"])))


if __name__ == "__main__":
    unittest.main()

