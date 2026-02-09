#Part1 (assisted by Claude & GPT5.0 )
import random
from typing import Optional, List, Tuple

BASE2IDX: dict[str, int] = {base: idx for idx, base in enumerate("ATCG")}

# Position weight matrix for motif scoring
MOTIF: list[list[float]] = [
    [0.5, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0, 2, -99, -99, 0.5],  # A
    [0, 0, 0, 0, 0, 0, 0, 0, 0, -99, 2, -99, 0],  # T
    [0, 0, 0, 0, 0, 0, 0, 0, 0, -99, -99, -99, 0],  # C
    [0.5, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0, 0.5, -99, 2, 0]  # G
]

# Default canonical codons
DEFAULT_START_CODONS = ("ATG", "GTG")
DEFAULT_STOP_CODONS = ("TAA", "TAG", "TGA")


def scan_seq(
        sequence: str,
        start_codons: Optional[List[str]] = None,
        stop_codons: Optional[List[str]] = None,
) -> List[Tuple[str, int, int]]:
    """（claude AI）Find potential open reading frames (ORFs) in the given sequence and return positional information.
    Args:
        sequence (str): Sequence of contiguous nucleotides.
        start_codons (Optional[List[str]]): List of canonical or non-canonical start codons. Defaults to None.
        stop_codons (Optional[List[str]]): List of canonical or non-canonical stop codons. Defaults to None.

    Returns:
        List[Tuple[str, int, int]]: Tuples containing the ORF sequence, start position relative to the contig, and ORF length.
    """
    if start_codons is None:
        start_codons = DEFAULT_START_CODONS
    if stop_codons is None:
        stop_codons = DEFAULT_STOP_CODONS

    # Convert to uppercase for consistency
    sequence = sequence.upper()
    orfs = []

    # Scan through the sequence looking for start codons
    i = 0
    while i < len(sequence) - 2:
        # Check if current position is a start codon
        codon = sequence[i:i + 3]
        if codon in start_codons:
            # Found a start codon, now look for stop codon in frame
            start_pos = i
            j = i + 3

            # Scan in frame (increments of 3) for stop codon
            while j + 2 < len(sequence):
                stop_codon = sequence[j:j + 3]
                if stop_codon in stop_codons:
                    # Found stop codon - extract ORF (including stop codon)
                    orf_seq = sequence[start_pos:j + 3]
                    orf_length = len(orf_seq)
                    orfs.append((orf_seq, start_pos, orf_length))
                    break
                j += 3
            else:
                # No stop codon found - ORF extends to end of sequence
                orf_seq = sequence[start_pos:]
                orf_length = len(orf_seq)
                # Only add if length is divisible by 3
                if orf_length % 3 == 0:
                    orfs.append((orf_seq, start_pos, orf_length))

        i += 1

    return orfs


def score_motif(
        motif_seq: str,
        motif_scoring_matrix: Optional[List[List[float]]] = None,
) -> float:
    """Generate a motif score for the provided sequence using the given scoring matrix.

    Args:
        motif_seq (str): 13 base pair motif sequence.
        motif_scoring_matrix (Optional[List[List[float]]]): 2D position-by-base score matrix.
            If None, uses global MOTIF.

    Returns:
        float: Motif score calculated for the sequence.
    """
    if motif_scoring_matrix is None:
        motif_scoring_matrix = MOTIF

    # Convert sequence to uppercase
    motif_seq = motif_seq.upper()

    # Validate length
    if len(motif_seq) != 13:
        raise ValueError(f"Motif sequence must be exactly 13 bp, got {len(motif_seq)}")

    score = 0.0

    # Score each position
    for position, base in enumerate(motif_seq):
        if base not in BASE2IDX:
            # Handle unknown bases - could skip or use penalty
            continue

        base_idx = BASE2IDX[base]
        score += motif_scoring_matrix[base_idx][position]

    return score


def parse_fasta(filename: str) -> List[Tuple[str, str]]:
    """Parse a FASTA file and return list of (header, sequence) tuples.

    Args:
        filename (str): Path to FASTA file.

    Returns:
        List[Tuple[str, str]]: List of (header, sequence) tuples.
    """
    sequences = []
    current_header = None
    current_seq = []

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                # Save previous sequence if exists
                if current_header is not None:
                    sequences.append((current_header, ''.join(current_seq)))

                # Start new sequence
                current_header = line[1:]  # Remove '>'
                current_seq = []
            else:
                current_seq.append(line)

        # Add last sequence
        if current_header is not None:
            sequences.append((current_header, ''.join(current_seq)))

    return sequences


def identify_ORFs(
        fasta_input: str,
        score_cutoff: float,
        min_length: int,
        output_filename: str,
        start_codons: Optional[List[str]] = None,
        stop_codons: Optional[List[str]] = None,
) -> None:
    """Collect candidate ORFs from contigs and write them to a specified file.

    Args:
        fasta_input (str): FASTA file containing contigs to analyze.
        score_cutoff (float): Threshold score to determine if a candidate ORF is selected.
        min_length (int): Minimum allowed length for ORF candidates.
        output_filename (str): Filename to write selected ORFs in FASTA format.
        start_codons (Optional[List[str]]): Custom start codons. Defaults to None.
        stop_codons (Optional[List[str]]): Custom stop codons. Defaults to None.

    Returns:
        None
    """
    # Parse input FASTA file
    contigs = parse_fasta(fasta_input)

    # Open output file
    with open(output_filename, 'w') as out_f:
        orf_count = 0

        # Process each contig
        for contig_header, sequence in contigs:
            # Find all ORFs in this contig
            orfs = scan_seq(sequence, start_codons, stop_codons)

            # Filter and score each ORF
            for orf_idx, (orf_seq, start_pos, orf_length) in enumerate(orfs, 1):
                # Check length requirement (must be >= min_length and divisible by 3)
                if orf_length < min_length or orf_length % 3 != 0:
                    continue

                # Extract 13bp motif for scoring (use first 13 bases of ORF)
                if len(orf_seq) >= 13:
                    motif = orf_seq[:13]
                    score = score_motif(motif)

                    # Check if score meets cutoff
                    if score >= score_cutoff:
                        orf_count += 1
                        # Write to output file
                        header = f">contig {contig_header} | Length {orf_length} | at position {start_pos}"
                        out_f.write(header + '\n')
                        out_f.write(orf_seq + '\n')

    print(f"Identified {orf_count} high-quality ORFs and wrote to {output_filename}")


def generate_reads(
        read_length: int = 20,
        n_reads: int = 20,
        alphabet: str = "ACGT",
) -> List[str]:
    """Generate a list of synthetic reads from the given alphabet.

    Args:
        read_length (int): Length of each read to be generated. Defaults to 20.
        n_reads (int): Number of reads to generate. Defaults to 20.
        alphabet (str): String indicating allowed nucleotide bases. Defaults to "ACGT".

    Returns:
        List[str]: List of random DNA/RNA sequences.
    """
    return ["".join(random.choices(alphabet, k=read_length)) for _ in range(n_reads)]


# Example usage and testing
if __name__ == "__main__":
    # Run the main identification pipeline
    identify_ORFs(
        fasta_input="spaceSeq.fa",
        score_cutoff=7.25,
        min_length=60,
        output_filename="output_orfs.fa"
    )

    # Part 3: Simulate random sequences for analysis
    print("\n--- Part 3: Simulating random sequences ---")

    # Generate random sequences for analysis
    n_simulations = 1000
    read_length = 150
    random_sequences = generate_reads(read_length=read_length, n_reads=n_simulations)

    orf_lengths = []
    sequences_with_long_orfs = 0

    for seq in random_sequences:
        orfs = scan_seq(seq, start_codons=["ATG"], stop_codons=DEFAULT_STOP_CODONS)
        for orf_seq, start_pos, orf_length in orfs:
            orf_lengths.append(orf_length)
            if orf_length > 60:
                sequences_with_long_orfs += 1
                break  # Count each sequence only once

    print(f"Generated {n_simulations} random sequences of length {read_length}")
    print(f"Found {len(orf_lengths)} total ORFs")
    print(f"Fraction with ORFs > 60bp: {sequences_with_long_orfs / n_simulations:.4f}")

    if orf_lengths:
        print(f"Mean ORF length: {sum(orf_lengths) / len(orf_lengths):.2f}")
        print(f"Min ORF length: {min(orf_lengths)}")
        print(f"Max ORF length: {max(orf_lengths)}")