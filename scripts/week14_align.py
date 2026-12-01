"""벼과 예비 표본의 단백질 정렬, 코돈 역매핑 및 잔기 빈도를 계산한다."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from week12_collect import write_csv


def project_codons(aligned, cds, table):
    """단백질 공백에 ---를 삽입하고 종결 코돈을 뺀 CDS를 같은 읽는 틀로 정렬한다."""
    protein = aligned.replace("-", "")
    if str(Seq(cds).translate(table=table, cds=True)) != protein:
        raise ValueError("Aligned protein does not match the complete CDS translation")
    codons = iter(cds[index:index + 3] for index in range(0, len(cds) - 3, 3))
    return "".join("---" if amino_acid == "-" else next(codons) for amino_acid in aligned)


def residue_profile(alignments, metadata, reference):
    """참조 서열 번호와 정렬 열을 연결하여 C3·C4의 잔기 개수와 공백 수를 제공한다."""
    position = 0
    for column, reference_residue in enumerate(reference, 1):
        if reference_residue != "-":
            position += 1
        groups = {"C3": Counter(), "C4": Counter()}
        pooled = Counter()
        for ident, alignment in alignments.items():
            residue = alignment[column - 1]
            groups[metadata[ident]["photosynthesis_type"]][residue] += 1
            pooled[residue] += 1
        row = {"alignment_column": column, "reference_residue": reference_residue,
               "reference_position": position if reference_residue != "-" else "",
               "observed_residues": len(set(pooled) - {"-"}),
               "coverage": sum(pooled.values()) - pooled["-"]}
        for label, counts in groups.items():
            row[label.lower() + "_gaps"] = counts["-"]
            row[label.lower() + "_residue_counts"] = "|".join(
                f"{residue}:{count}" for residue, count in sorted(counts.items()) if residue != "-")
        yield row


def read_inputs(folder):
    with (folder / "provisional_species_metrics.csv").open(encoding="utf-8", newline="") as file:
        metadata = {row["wcvp_id"]: row for row in csv.DictReader(file)}
    cds_path = folder / "provisional_cds.fasta"
    protein_path = folder / "provisional_proteins.fasta"
    dna = SeqIO.to_dict(SeqIO.parse(cds_path, "fasta"))
    proteins = SeqIO.to_dict(SeqIO.parse(protein_path, "fasta"))
    if len(metadata) < 2 or set(metadata) != set(dna) or set(dna) != set(proteins):
        raise ValueError("Expected at least two matching species across FASTA and metadata")
    return metadata, dna, proteins


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--screen", type=Path, required=True)
    cli.add_argument("--muscle", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--reference-name", default="Zea mays")
    cli.add_argument("--threads", type=int, default=4)
    args = cli.parse_args()
    metadata, dna, proteins = read_inputs(args.screen)
    reference_ids = [ident for ident, row in metadata.items()
                     if row["accepted_name"].casefold() == args.reference_name.casefold()]
    if len(reference_ids) != 1:
        raise ValueError(f"Expected one reference species named {args.reference_name}")
    reference_id, = reference_ids
    args.output.mkdir(parents=True, exist_ok=True)
    protein_out = args.output / "provisional_aligned_protein.fasta"
    mode = "-super5" if len(proteins) > 150 else "-align"
    temp = protein_out.with_suffix(".tmp")
    with (args.output / "muscle.log").open("w", encoding="utf-8") as log:
        subprocess.run([str(args.muscle.resolve()), "-version"], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
        subprocess.run([str(args.muscle.resolve()), mode,
                        str(args.screen / "provisional_proteins.fasta"), "-output", str(temp),
                        "-threads", str(args.threads)], stdout=log, stderr=subprocess.STDOUT, check=True)
    alignments = {row.id: str(row.seq).upper() for row in SeqIO.parse(temp, "fasta")}
    lengths = {len(seq) for seq in alignments.values()}
    if set(alignments) != set(metadata) or len(lengths) != 1 or 0 in lengths:
        raise ValueError("MUSCLE output is missing species or has inconsistent lengths")
    cds_out = args.output / "provisional_aligned_cds.fasta"
    projected = []
    for ident in dna:
        if alignments[ident].replace("-", "") != str(proteins[ident].seq):
            raise ValueError(f"MUSCLE changed the protein sequence for {ident}")
        codons = project_codons(alignments[ident], str(dna[ident].seq),
                               int(metadata[ident]["translation_table"]))
        projected.append(SeqRecord(Seq(codons), id=ident, description=metadata[ident]["accepted_name"]))
    SeqIO.write(projected, cds_out, "fasta")
    temp.replace(protein_out)
    columns = ("alignment_column", "reference_position", "reference_residue", "observed_residues",
               "coverage", "c3_gaps", "c3_residue_counts", "c4_gaps", "c4_residue_counts")
    profile = list(residue_profile(alignments, metadata, alignments[reference_id]))
    write_csv(args.output / "provisional_residue_profile.csv", columns, profile)
    write_csv(args.output / "provisional_candidate_sites.csv", columns,
              (row for row in profile if row["reference_position"] in {149, 309}))
    print(f"{len(alignments)} species | {next(iter(lengths))} protein alignment columns | "
          f"{sum(row['observed_residues'] > 1 for row in profile)} variable columns | "
          f"Reference: {args.reference_name} ({reference_id})")


if __name__ == "__main__":
    main()
