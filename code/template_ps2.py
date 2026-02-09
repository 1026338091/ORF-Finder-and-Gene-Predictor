import random

BASE2IDX: dict[str, int] = {base: idx for idx, base in enumerate("ATCG")}

# Consider what the effect of these numbers mean.
MOTIF: list[list[float]] = [
    [0.5, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0,   2, -99, -99, 0.5], # A
    [  0,   0,   0,   0, 0, 0, 0, 0, 0, -99,   2, -99,   0], # T
    [  0,   0,   0,   0, 0, 0, 0, 0, 0, -99, -99, -99,   0], # C
    [0.5, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0, 0.5, -99,   2,   0]  # G
]


def scan_seq(
    sequence: str,
    start_codons: Optional[List[str]] = None,
    stop_codons: Optional[List[str]] = None,
) -> List[Tuple[str, int, int]]:
    """Find potential open reading frames (ORFs) in the given sequence and return positional information.

    Args:
        sequence (str): Sequence of contiguous nucleotides.
        start_codons (Optional[List[str]]): List of canonical or non-canonical start codons. Defaults to None.
        stop_codons (Optional[List[str]]): List of canonical or non-canonical stop codons. Defaults to None.

    Returns:
        List[Tuple[str, int, int]]: Tuples containing the ORF sequence, start position relative to the contig, and ORF length.
    """
    pass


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
    pass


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
    pass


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