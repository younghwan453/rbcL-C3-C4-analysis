"""시금치 1RCX 잔기 번호를 RefSeq와 벼과 단백질 정렬에 대응시킨다."""

import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1

from week12_collect import write_csv
from week14_screen import rows


POSITIONS = (149, 309)


def structure_residues(path, reference):
    data = MMCIF2Dict(path)
    prefix = "_pdbx_poly_seq_scheme."
    fields = ("pdb_strand_id", "auth_seq_num", "seq_id", "mon_id")
    residues = {}
    for chain, author_number, sequence_number, residue in zip(
            *(data[prefix + field] for field in fields), strict=True):
        if chain == "L" and author_number in {str(position) for position in POSITIONS}:
            position = int(author_number)
            if position in residues or int(sequence_number) != position:
                raise ValueError(f"Unexpected PDB numbering at {position}")
            residues[position] = seq1(residue)
    if residues != {position: reference[position - 1] for position in POSITIONS}:
        raise ValueError("Spinach RefSeq and PDB 1RCX residue numbers disagree")
    return residues


def alignment_positions(reference, anchor):
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    pairs = aligner.align(reference, anchor.replace("-", ""))
    if len(pairs) != 1:
        raise ValueError("Ambiguous best reference protein alignment")
    ref_blocks, anchor_blocks = pairs[0].aligned
    columns = [index for index, residue in enumerate(anchor, 1) if residue != "-"]
    result = {}
    for position in POSITIONS:
        for (start, stop), (anchor_start, _) in zip(ref_blocks, anchor_blocks, strict=True):
            if start <= position - 1 < stop:
                anchor_index = int(anchor_start + position - 1 - start)
                result[position] = (anchor_index + 1, columns[anchor_index])
                break
        if position not in result:
            raise ValueError(f"Spinach position {position} did not align to the maize reference")
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--spinach", type=Path, required=True)
    cli.add_argument("--structure", type=Path, required=True)
    cli.add_argument("--aligned", type=Path, required=True)
    args = cli.parse_args()
    reference = SeqIO.read(args.spinach, "fasta")
    if reference.id != "NP_054944.1" or len(reference.seq) != 475:
        raise ValueError("Expected 475-residue spinach RefSeq NP_054944.1")
    residues = structure_residues(args.structure, str(reference.seq))
    aligned = SeqIO.to_dict(SeqIO.parse(args.aligned / "provisional_aligned_protein.fasta", "fasta"))
    metadata = {row["wcvp_id"]: row for row in rows(args.aligned / "provisional_species_metrics.csv")}
    if set(aligned) != set(metadata):
        raise ValueError("Metadata and alignment species IDs differ")
    maize_id, = [ident for ident, row in metadata.items() if row["accepted_name"] == "Zea mays"]
    maize = str(aligned[maize_id].seq)
    positions = alignment_positions(str(reference.seq), maize)
    mappings, group_rows = [], []
    for position, (maize_position, column) in positions.items():
        mapping = {"pdb": "1RCX", "pdb_author_chain": "L", "spinach_accession": reference.id,
                   "spinach_position": position, "spinach_residue": residues[position],
                   "maize_accession": metadata[maize_id]["protein_accession"], "maize_position": maize_position,
                   "maize_residue": maize[column - 1], "alignment_column": column}
        mappings.append(mapping)
        for ident, record in aligned.items():
            row = metadata[ident]
            group_rows.append({"wcvp_id": ident, "accepted_name": row["accepted_name"],
                               "photosynthesis_type": row["photosynthesis_type"],
                               "spinach_position": position, "alignment_column": column,
                               "residue": str(record.seq[column - 1])})
        print(mapping)
    write_csv(args.aligned / "provisional_spinach_position_map.csv", tuple(mappings[0]), mappings)
    write_csv(args.aligned / "provisional_species_candidate_residues.csv", tuple(group_rows[0]), group_rows)


if __name__ == "__main__":
    main()
