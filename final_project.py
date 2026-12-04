# William Ikejiri
# Bioinformatics CS 5393 - Fall 2026
# Final Project - Bioinformatics Pipeline

# Defining imports
import argparse
import math
import os
import sys
from decimal import Decimal, ROUND_DOWN

# Validating CLI arguments
def parse_arguments():
    parser = argparse.ArgumentParser(description="CS 5393 Bioinformatics Pipeline")
    parser.add_argument("-i", "--input", required=True, help="Input FASTA file of DNA sequences")
    parser.add_argument("-o", "--output", required=True, help="Output path and filename prefix")
    parser.add_argument("-s", "--inputmatrix", required=True, help="Nucleotide scoring matrix file")
    args = parser.parse_args()

    # Validate that input FASTA and scoring matrix files exist
    if not os.path.isfile(args.input):
        sys.exit(f"Error: Input FASTA file does not exist: {args.input}")
    if not os.path.isfile(args.inputmatrix):
        sys.exit(f"Error: Scoring matrix file does not exist: {args.inputmatrix}")

    # Validate that the output destination directory exists
    out_dir = os.path.dirname(args.output)
    if out_dir and not os.path.isdir(out_dir):
        sys.exit(f"Error: Output directory does not exist: {out_dir}")
    return args

# NEW: Extract clean sequence identifier (no '>', no description, no annotations)
# Used for .dist.tsv and .tree.nwk
def get_clean_id(header):
    return header[1:].strip().split()[0]

# NEW: Truncate a float to exactly 6 digits past the decimal point (no rounding)
# Using Decimal(str(...)) avoids binary float artifacts
def format_truncated_six(value):
    return str(Decimal(str(value)).quantize(Decimal("0.000001"), rounding=ROUND_DOWN))


# =============================================================================
# SHARED I/O FUNCTIONS (REUSED / MODIFIED FROM ASSIGNMENTS #1-#4)
# =============================================================================

# Extracting data from fasta file with a change to accept filepath arg and skip blank lines
# Very similar to assignment 4
def read_fasta_file(filepath):
    data = []
    with open(filepath, 'r') as infile:
        identifier = ""
        sequence = ""
        for line in infile:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">") and not identifier:
                identifier = line

            elif line.startswith(">") and identifier:
                data.append((identifier, len(sequence), sequence))
                identifier = line
                sequence = ""

            elif not line.startswith(">"):
                sequence += line

        if identifier:
            data.append((identifier, len(sequence), sequence))
    return data  # Returns list containing separated sequence details


# Same as previous assignments, reading the substitution matrx and adding it to a dictionary
def read_substitution_matrix_file(filepath):
    substitution_matrix = {}

    with open(filepath, 'r') as infile:
        lines = infile.readlines()

    # In case the line is empty
    lines = [line for line in lines if line.strip()]

    # Read headers
    headers = lines[0].split()

    for line in lines[1:]:
        parts = line.split()
        row_aa = parts[0]  # Getting the row label
        scores = parts[1:]  # Getting the scores present in the same line

        # Map each score to the corresponding row, column pair
        for i, score in enumerate(scores):
            col_aa = headers[i]
            substitution_matrix[(row_aa, col_aa)] = int(score)  # Assigning the score to the pair

    return substitution_matrix


# MODIFIED (from Assignments #1 and #4): Unified FASTA writer supporting Standard, Clustered, and MSA formats
# Uses strict 80-char slicing from Assignment #4 instead of textwrap.fill (which breaks on '-' gaps)
def write_fasta_file(filepath, records, include_size=False, score=None):
    with open(filepath, 'w') as outfile:
        for record in records:
            identifier = record[0]
            sequence = record[2]

            header = identifier
            if include_size:
                size = record[3]
                header += "; size=" + str(size)
            if score is not None:
                header += "; score=" + str(score)

            outfile.write(header + "\n")
            for start in range(0, len(sequence), 80):
                outfile.write(sequence[start:start + 80] + "\n")

# =============================================================================
# STAGE 1: FASTA READING AND SORTING (REUSED FROM ASSIGNMENT #1)
# =============================================================================

# REUSED (from Assignment #1): Stable sort sequences from longest to shortest
# Python's sort/sorted uses Timsort, which preserves input order on equal lengths
def sort_sequences(data):
    return sorted(data, key=lambda x: x[1], reverse=True)

# =============================================================================
# PAIRWISE ALIGNMENT: NEEDLEMAN-WUNSCH (REUSED / OPTIMIZED FROM ASSIGNMENTS #2 & #4)
# =============================================================================

# MODIFIED (from Assignment #4): Two-row DP scoring (eliminates 2D score_matrix and per-row allocations)
# Keeps exact Diag -> Up -> Left tie-breaking and score_only path from Assignment #4
# Implements optimization where only 1D score rows for the score matrix to save space
def needleman_wunsch(substitution_matrix, seq1, seq2, score_only=False):

    # Rows for length of left sequence and cols for length of top sequence
    rows, cols = len(seq2), len(seq1)

    # Pre-fetching gap scores so we don't have to search through the substitution matrix dictionary
    left_gap_scores = [substitution_matrix[('-', character)] for character in seq1]

    # Precompute row match arrays for each unique character in seq2 (exact speedup for inner loop)
    row_scores_by_char = {
        ch: [substitution_matrix[(ch, c)] for c in seq1]
        for ch in set(seq2)
    }

    # Pre-allocate two 1D score rows to swap each iteration (O(L) score memory instead of O(L^2))
    # Implements optimization where only 1D score rows for the score matrix to save space
    prev_score_row = [0] * (cols + 1)
    curr_score_row = [0] * (cols + 1)

    # Initialize the top row
    for y in range(1, cols + 1):
        prev_score_row[y] = prev_score_row[y - 1] + left_gap_scores[y - 1]

    # Version with no traceback matrix, only score, for optimization of runtime
    if score_only:
        for x in range(1, rows + 1):
            seq2_char = seq2[x - 1]
            up_gap_score = substitution_matrix[(seq2_char, '-')]
            match_row = row_scores_by_char[seq2_char]

            curr_score_row[0] = prev_score_row[0] + up_gap_score

            # Loop through and calculate the scores for the remainder of the row, same as original function
            for y in range(1, cols + 1):
                diagonal_score = prev_score_row[y - 1] + match_row[y - 1]
                up_score = prev_score_row[y] + up_gap_score
                left_score = curr_score_row[y - 1] + left_gap_scores[y - 1]

                # Tie breaking logic: Diag -> Up -> Left
                if diagonal_score >= up_score and diagonal_score >= left_score:
                    curr_score_row[y] = diagonal_score
                elif up_score >= left_score:
                    curr_score_row[y] = up_score
                else:
                    curr_score_row[y] = left_score

            # Swap row buffers in O(1) without allocating a new list
            prev_score_row, curr_score_row = curr_score_row, prev_score_row

        # Return final score at the bottom right of what would be the score matrix
        return "", "", prev_score_row[cols]

    # Full alignment path: 1-byte-per-cell traceback matrix + two 1D score rows =============================
    # Traceback codes: 1 = Diagonal, 2 = Up, 3 = Left
    traceback_matrix = [bytearray(cols + 1) for _ in range(rows + 1)]

    # Fill out top row of traceback matrix as per algorithms' description
    top_trace_row = traceback_matrix[0]
    for y in range(1, cols + 1):
        top_trace_row[y] = 3  # Left

    # Filling in matrices =================================================================================
    for x in range(1, rows + 1):
        seq2_char = seq2[x - 1]
        up_gap_score = substitution_matrix[(seq2_char, '-')]
        match_row = row_scores_by_char[seq2_char]
        curr_trace_row = traceback_matrix[x]

        # Fill left column entry for this row
        curr_score_row[0] = prev_score_row[0] + up_gap_score
        curr_trace_row[0] = 2  # Up

        for y in range(1, cols + 1):
            # Calculate the three possible scores and then apply hierarchy logic ========================
            diagonal_score = prev_score_row[y - 1] + match_row[y - 1]
            up_score = prev_score_row[y] + up_gap_score
            left_score = curr_score_row[y - 1] + left_gap_scores[y - 1]

            # Tie breaking rules ==================================
            # Diag -> Up -> Left
            if diagonal_score >= up_score and diagonal_score >= left_score:
                curr_score_row[y] = diagonal_score
                curr_trace_row[y] = 1  # Diagonal
            elif up_score >= left_score:
                curr_score_row[y] = up_score
                curr_trace_row[y] = 2  # Up
            else:
                curr_score_row[y] = left_score
                curr_trace_row[y] = 3  # Left

        # Swap row buffers so curr_score_row becomes prev_score_row for the next row
        prev_score_row, curr_score_row = curr_score_row, prev_score_row

    # Getting final alignment score from the bottom right cell ============================================
    score = prev_score_row[cols]

    # Doing traceback and constructing sequences ======================================
    sequence_1_aligned = []
    sequence_2_aligned = []

    # Starting at the bottom of traceback matrix
    x, y = rows, cols

    # Loop until we get to position (0,0)
    while x > 0 or y > 0:
        direction = traceback_matrix[x][y]

        # Add letter to both if diagonal
        if direction == 1:
            sequence_1_aligned.append(seq1[y - 1])
            sequence_2_aligned.append(seq2[x - 1])
            x -= 1
            y -= 1

        # Insert gap in sequence 1 and move up
        elif direction == 2:
            sequence_1_aligned.append("-")
            sequence_2_aligned.append(seq2[x - 1])
            x -= 1

        # Insert gap in sequence 2 and move left
        elif direction == 3:
            # Left means seq1 character aligns with a gap in seq2
            sequence_1_aligned.append(seq1[y - 1])
            sequence_2_aligned.append("-")
            y -= 1

    # Reverse lists and join into final strings
    sequence_1_aligned = "".join(reversed(sequence_1_aligned))
    sequence_2_aligned = "".join(reversed(sequence_2_aligned))

    # Return final things
    return sequence_1_aligned, sequence_2_aligned, score

# NEW: Exact banded Needleman-Wunsch for Stage 2 identity checks (Ukkonen 1985 / Chao et al. 1992)
# Guaranteed to return the exact same True/False decision as full Needleman-Wunsch for DNA sequences
# Includes dynamic NEG_INF (Edge Case A) and negative-coefficient bound handling (Edge Case C)
# !! More references to the code and equations can be found in the transcript with Gemini !!
def banded_nw_meets_identity(substitution_matrix, seq1, seq2, identity_threshold=97):
    rows, cols = len(seq2), len(seq1)
    if rows == 0 or cols == 0:
        return False

    min_len = rows if rows < cols else cols
    max_len = rows if rows >= cols else cols

    # Derive exact score bounds directly from the loaded DNA substitution matrix
    dna_bases = [b for b in ('A', 'C', 'G', 'T') if (b, b) in substitution_matrix]
    max_match = max(substitution_matrix[(b, b)] for b in dna_bases)
    min_match = min(substitution_matrix[(b, b)] for b in dna_bases)
    min_mismatch = min(
        substitution_matrix[(a, b)] for a in dna_bases for b in dna_bases if a != b
    )
    gap_scores = (
        [substitution_matrix[(b, '-')] for b in dna_bases]
        + [substitution_matrix[('-', b)] for b in dna_bases]
    )
    max_gap = max(gap_scores)
    min_gap = min(gap_scores)
    worst_nonmatch = min(min_mismatch, min_gap)

    # Exact integer coefficients:
    # S_lower = bound_len * min_ident_coeff / 100
    # Score loss per gap = (max_match - 2 * max_gap) / 2
    min_ident_coeff = (
        identity_threshold * min_match + (100 - identity_threshold) * worst_nonmatch
    )
    gap_cost_2x = max_match - 2 * max_gap

    # Fall back to full NW only if the scoring matrix violates the basic preconditions for banding
    if max_match <= 0 or min_match < worst_nonmatch or gap_cost_2x <= 0:
        aligned_1, aligned_2, _ = needleman_wunsch(substitution_matrix, seq1, seq2, score_only=False)
        return meets_identity_threshold(aligned_1, aligned_2, identity_threshold)

    # Edge Case C: handle harsh gap penalties where min_ident_coeff < 0 without falling back to full NW
    # When min_ident_coeff >= 0, A >= max_len minimizes A * coeff.
    # When min_ident_coeff < 0, A <= floor(100 * min_len / identity_threshold) minimizes A * coeff.
    bound_len = max_len if min_ident_coeff >= 0 else (100 * min_len) // identity_threshold

    # Compute exact integer cap on total gaps (g_cap) for any alignment reaching S_lower
    len_diff = abs(rows - cols)
    numerator = 100 * (rows + cols) * max_match - 2 * bound_len * min_ident_coeff
    if numerator < 0:
        return False

    max_gaps = numerator // (100 * gap_cost_2x)
    if max_gaps < len_diff:
        return False

    extra_diag = (max_gaps - len_diff) // 2

    # If the band covers the full width anyway, use standard NW directly
    if len_diff + 2 * extra_diag + 1 >= cols:
        aligned_1, aligned_2, _ = needleman_wunsch(substitution_matrix, seq1, seq2, score_only=False)
        return meets_identity_threshold(aligned_1, aligned_2, identity_threshold)

    # Diagonal bounds for d = x - y covering [min(0, rows-cols) - E, max(0, rows-cols) + E]
    diag_diff = rows - cols
    d_min = (diag_diff if diag_diff < 0 else 0) - extra_diag
    d_max = (diag_diff if diag_diff > 0 else 0) + extra_diag

    # Pre-fetch gap and match scores
    left_gap_scores = [substitution_matrix[('-', character)] for character in seq1]
    row_scores_by_char = {
        ch: [substitution_matrix[(ch, c)] for c in seq1]
        for ch in set(seq2)
    }

    # Edge Case A: dynamic sentinel guaranteed strictly below any reachable score for arbitrary L and matrices
    max_abs_score = max(abs(v) for v in substitution_matrix.values())
    NEG_INF = -(max_abs_score * (rows + cols + 2) * 2 + 1)

    # Two 1D score rows + per-row compact banded traceback slices
    prev_score_row = [NEG_INF] * (cols + 1)
    curr_score_row = [NEG_INF] * (cols + 1)
    row_starts = [0] * (rows + 1)
    traceback_rows = [None] * (rows + 1)

    # Initialize row 0 within the band: y in [0, min(cols, -d_min)]
    y_end_0 = cols if -d_min > cols else -d_min
    trace_0 = bytearray(y_end_0 + 1)
    prev_score_row[0] = 0
    for y in range(1, y_end_0 + 1):
        prev_score_row[y] = prev_score_row[y - 1] + left_gap_scores[y - 1]
        trace_0[y] = 3  # Left
    traceback_rows[0] = trace_0

    # Fill banded DP rows
    for x in range(1, rows + 1):
        y_start = x - d_max
        if y_start < 0:
            y_start = 0
        y_end = x - d_min
        if y_end > cols:
            y_end = cols

        row_starts[x] = y_start
        curr_trace_row = bytearray(y_end - y_start + 1)
        traceback_rows[x] = curr_trace_row

        seq2_char = seq2[x - 1]
        up_gap_score = substitution_matrix[(seq2_char, '-')]
        match_row = row_scores_by_char[seq2_char]

        if y_start == 0:
            curr_score_row[0] = prev_score_row[0] + up_gap_score
            curr_trace_row[0] = 2  # Up
            loop_start = 1
        else:
            # Guard cell just left of the band so Left move at y == y_start cannot win
            curr_score_row[y_start - 1] = NEG_INF
            loop_start = y_start

        for y in range(loop_start, y_end + 1):
            diagonal_score = prev_score_row[y - 1] + match_row[y - 1]
            up_score = prev_score_row[y] + up_gap_score
            left_score = curr_score_row[y - 1] + left_gap_scores[y - 1]

            # Exact Diag -> Up -> Left tie-breaking
            if diagonal_score >= up_score and diagonal_score >= left_score:
                curr_score_row[y] = diagonal_score
                curr_trace_row[y - y_start] = 1  # Diagonal
            elif up_score >= left_score:
                curr_score_row[y] = up_score
                curr_trace_row[y - y_start] = 2  # Up
            else:
                curr_score_row[y] = left_score
                curr_trace_row[y - y_start] = 3  # Left

        prev_score_row, curr_score_row = curr_score_row, prev_score_row

    # If the optimal score falls strictly below S_lower, >= 97% identity is impossible (skip traceback)
    final_score = prev_score_row[cols]
    if final_score * 100 < bound_len * min_ident_coeff:
        return False

    # Traceback inside the band, counting exact matches and alignment length directly
    exact_matches = 0
    alignment_length = 0
    x, y = rows, cols

    while x > 0 or y > 0:
        direction = traceback_rows[x][y - row_starts[x]]
        alignment_length += 1

        if direction == 1:
            if seq1[y - 1] == seq2[x - 1]:
                exact_matches += 1
            x -= 1
            y -= 1
        elif direction == 2:
            x -= 1
        elif direction == 3:
            y -= 1

    return exact_matches * 100 >= identity_threshold * alignment_length

# =============================================================================
# STAGE 2: OTU CLUSTERING (NEW, USING NEEDLEMAN-WUNSCH FROM ASSIGNMENTS #2 & #4)
# =============================================================================

# NEW: Check exact unrounded percent identity >= threshold (default 97%)
# Gaps do not count as matches, but contribute to full alignment length
# Returns boolean
def meets_identity_threshold(aligned_1, aligned_2, threshold_percent=97):
    alignment_length = len(aligned_1)
    if alignment_length == 0:
        return False
    exact_matches = sum(1 for a, b in zip(aligned_1, aligned_2) if a == b and a != '-')
    # Integer cross-multiplication avoids floating-point rounding inaccuracy
    return exact_matches * 100 >= threshold_percent * alignment_length

# Main part of stage 2
# Returns list of (identifier, length, representative_sequence, size) in OTU creation order
# cluster_otus() is taking the sorted sequences from stage 1 and grouping them into OTUs, with the constraint of needing to be 97% similar to the representative
def cluster_otus(substitution_matrix, sorted_data, identity_threshold=97):
    # empty check
    if not sorted_data:
        return []

    # Step 1 ====================
    # Take the first (longest) sequence as the representative of the first OTU.
    # First (longest) sequence becomes representative of the first OTU
    # Stored temporarily as mutable lists: [identifier, length, sequence, size]
    first_id, first_len, first_seq = sorted_data[0]
    otus = [[first_id, first_len, first_seq, 1]]

    # Step 2 ==========================
    # For each subsequent sequence, compare it against each existing OTU representative in the order those OTUs were created.
    for identifier, seq_len, seq in sorted_data[1:]:
        # The assigned flag records whether a sequence belongs to an OTU
        assigned = False

        for otu in otus:
            # Get representative sequences and length from list, where it is stored as [identifier, length, sequence, size]
            # Each sequence is compared against the existing representatives in the order they were created
            representative_seq = otu[2]  # The DNA string from the representative
            representative_len = otu[1]

            # Exact shortcut 1: identical sequences are guaranteed 100% identity
            if seq == representative_seq:
                otu[3] += 1
                assigned = True
                break

            # Code for a shortcut to save computation, where in any global alignment we need matches <= min_len and aligned_len >= max_len
            # If min_len / max_len < 0.97, reaching 97% identity is mathematically impossible
            min_len = seq_len if seq_len < representative_len else representative_len
            max_len = representative_len if seq_len < representative_len else seq_len
            if min_len * 100 < identity_threshold * max_len:
                continue

            # # Step 3 =============================
            # # Perform a Needleman–Wunsch global alignment and calculate percent identity
            # aligned_rep, aligned_seq, _ = needleman_wunsch(substitution_matrix, representative_seq, seq, score_only=False)
            #
            # # Step 4 ===============================
            # # If identity is at least 97%, assign the sequence to that representative's OTU and stop comparing it with other representatives.
            # # Checking if the identity threshold is met for the 2 aligned sequences from Needleman-Wunsch
            # if meets_identity_threshold(aligned_rep, aligned_seq, identity_threshold):
            #     # Increasing the size of the OTU since it belongs to it and setting assigned flag as True
            #     otu[3] += 1
            #     assigned = True
            #     break

            # Combining steps 3 and 4 by using the optimization suggested by the AI agent
            # Using banded NW instead:
            # Perform exact banded Needleman-Wunsch global alignment and check unrounded percent identity
            if banded_nw_meets_identity(substitution_matrix, representative_seq, seq, identity_threshold):
                otu[3] += 1
                assigned = True
                break

        # Step 5 ================================
        # If no existing representative satisfies the threshold, create a new OTU using the current sequence as its representative.
        if not assigned:
            otus.append([identifier, seq_len, seq, 1])

    # Step 6 ========================
    # Count the number of original input records assigned to each OTU, including its representative.
    # Return immutable 4-tuples preserving OTU creation order
    # Format should match fasta file
    return [tuple(otu) for otu in otus]

# =============================================================================
# STAGE 3: CHIMERA DETECTION AND FILTERING (MODIFIED ASSIGNMENT #3 + NEW LOGIC)
# =============================================================================

# MODIFIED (from Assignment #3): Two-row DP scoring + bytearray traceback -> candidate match profile
# Keeps exact Stop -> Diag -> Up -> Left tie-breaking and curr_max >= max_score rule from Assignment #3
# Returns a candidate-indexed binary match_profile (1 if exact nucleotide match in local alignment, else 0)
# Implements optimization where only 1D score rows for the score matrix to save space
def smith_waterman_match_profile(substitution_matrix, candidate_seq, parent_seq):
    # Rows for length of left sequence (parent) and cols for length of top sequence (candidate)
    seq1, seq2 = candidate_seq, parent_seq
    rows, cols = len(seq2), len(seq1)

    # Pre-fetch gap scores and row match scores for exact inner-loop speedup
    left_gap_scores = [substitution_matrix[('-', character)] for character in seq1]
    row_scores_by_char = {
        ch: [substitution_matrix[(ch, c)] for c in seq1]
        for ch in set(seq2)
    }

    # Two 1D score rows (left column index 0 stays 0) + compact bytearray traceback =======================
    # Traceback codes: 0 = 'X' (Stop), 1 = Diagonal, 2 = Up, 3 = Left
    # Implements optimization to reduce storage needed, using a 1D array instead of the full score matrix
    prev_score_row = [0] * (cols + 1)
    curr_score_row = [0] * (cols + 1)
    traceback_matrix = [bytearray(cols + 1) for _ in range(rows + 1)]
    max_score = 0
    max_score_idx = (0, 0)

    # Filling in matrices =================================================================================
    for x in range(1, rows + 1):
        seq2_char = seq2[x - 1]
        up_gap_score = substitution_matrix[(seq2_char, '-')]
        match_row = row_scores_by_char[seq2_char]
        curr_trace_row = traceback_matrix[x]

        for y in range(1, cols + 1):
            # Calculate the three possible scores (stop score is 0) =============================
            diagonal_score = prev_score_row[y - 1] + match_row[y - 1]
            up_score = prev_score_row[y] + up_gap_score
            left_score = curr_score_row[y - 1] + left_gap_scores[y - 1]

            # Tie breaking rules ==================================
            # Stop -> Diag -> Up -> Left
            if 0 >= diagonal_score and 0 >= up_score and 0 >= left_score:
                curr_max = 0
                curr_trace_row[y] = 0  # Stop ('X')
            elif diagonal_score >= up_score and diagonal_score >= left_score:
                curr_max = diagonal_score
                curr_trace_row[y] = 1  # Diagonal
            elif up_score >= left_score:
                curr_max = up_score
                curr_trace_row[y] = 2  # Up
            else:
                curr_max = left_score
                curr_trace_row[y] = 3  # Left

            curr_score_row[y] = curr_max

            # Logic to keep track of which cell has the max score ==========================
            if curr_max >= max_score:
                max_score_idx = (x, y)
                max_score = curr_max

        # Swap 1D score buffers for the next row
        prev_score_row, curr_score_row = curr_score_row, prev_score_row

    # Doing traceback directly into a candidate-indexed positional match profile ==========
    # Positions outside the local alignment, mismatches, and candidate insertions stay 0

    match_profile = [0] * cols
    x, y = max_score_idx

    # Loop until we hit a Stop ('X' == 0) cell
    while traceback_matrix[x][y] != 0:
        direction = traceback_matrix[x][y]

        # Exact match only when diagonal AND nucleotides are identical
        if direction == 1:
            if seq1[y - 1] == seq2[x - 1]:
                # Swap 1 into match profile position
                match_profile[y - 1] = 1
            x -= 1
            y -= 1

        # Up: gap in candidate (seq1), move up along parent (seq2)
        elif direction == 2:
            x -= 1

        # Left: candidate insertion relative to parent (does not count as a match)
        elif direction == 3:
            y -= 1

    return match_profile


# NEW: Evaluate whether a candidate is chimeric using positional match profiles (S1, S2, S3)
# Follows the table in the PDF containing the different criteria for classifying it as chimeric
# Optimized with immediate early exit and exact algebraic branch-and-bound pruning for S3
def is_candidate_chimeric(candidate_len, profiles):
    # Initializing the different requirements for a chimeric candidate
    MIN_SEG_LEN = 50
    MIN_SEG_IDENTITY = 95       # 95% exact match identity within each segment
    MIN_IMPROVEMENT_S2_S1 = 6   # S2 - S1 >= 6
    MIN_IMPROVEMENT_S3_S2 = 6   # S3 - S2 >= 6 (when a valid S2 exists)
    MIN_IMPROVEMENT_S3_S1 = 12  # S3 - S1 >= 12
    MIN_INFORMATIVE = 3         # >= 3 informative matches on each side of a parent switch

    # Profiles are all the 0s and 1s representing the matches between a parent and candidates
    num_parents = len(profiles)
    length_of_candidate = candidate_len

    # Precompute cumulative match prefix sums: prefix_sums[p][i] = matches of parent p in [0, i)
    prefix_sums = []
    for parent in range(num_parents):
        counts = [0] * (length_of_candidate + 1)
        running = 0
        parent_profile = profiles[parent]
        for i in range(length_of_candidate):
            running += parent_profile[i]
            counts[i + 1] = running
        prefix_sums.append(counts)

    # 1. Single-Parent Score (S1): maximum total matching positions across any single eligible parent
    best_single_score = max(prefix_sums[p][length_of_candidate] for p in range(num_parents))

    # Classifying the candidate as nonchimeric if there are fewer than 2 parents or it is shorter than
    # 100 nucleotides (two segments of at least 50), since no multi-parent explanation is possible
    if num_parents < 2 or length_of_candidate < 2 * MIN_SEG_LEN:
        return False

    # Precompute pairwise informative-match prefix sums:
    # informative_match_prefix[p][q][i] = count of positions in [0, i) where candidate matches p (1) and differs from q (0)
    informative_match_prefix = [[None] * num_parents for _ in range(num_parents)]
    for parent in range(num_parents):
        parent_profile = profiles[parent]
        for other in range(num_parents):
            if parent == other:
                continue
            other_profile = profiles[other]
            row = [0] * (length_of_candidate + 1)
            running = 0
            for i in range(length_of_candidate):
                if parent_profile[i] == 1 and other_profile[i] == 0:
                    running += 1
                row[i + 1] = running
            informative_match_prefix[parent][other] = row

    # 2. Two-Parent Score (S2): best valid 2-segment split with distinct parents (left_parent != right_parent)
    # Needs to find a breakpoint split_k where the segments are [0, split_k) for the left parent
    # and [split_k, length_of_candidate) for the right parent, each at least 50 nucleotides long.
    # Also needs to check if split_k is valid against the other constraints
    # best_two_parent_score refers to S2
    s2_chimera_target = best_single_score + MIN_IMPROVEMENT_S2_S1
    best_two_parent_score = None

    for left_parent in range(num_parents):
        prefix_left_matches = prefix_sums[left_parent]
        for right_parent in range(num_parents):
            if left_parent == right_parent:
                continue
            prefix_right_matches = prefix_sums[right_parent]  # The count of the right parent's matches in positions [0, i)
            right_total = prefix_right_matches[length_of_candidate]  # Total matches of the right parent over the whole candidate
            left_over_right_info = informative_match_prefix[left_parent][right_parent]  # The count of positions where the left parent matches and the right parent doesn't
            right_over_left_info = informative_match_prefix[right_parent][left_parent]  # The count of positions where the right parent matches and the left parent doesn't
            total_right_over_left_info = right_over_left_info[length_of_candidate]  # The right_over_left_info positions over the entire candidate

            # Quick O(1) prune: check if enough informative matches exist across the whole candidate
            if left_over_right_info[length_of_candidate - MIN_SEG_LEN] < MIN_INFORMATIVE:
                continue
            if (total_right_over_left_info - right_over_left_info[MIN_SEG_LEN]) < MIN_INFORMATIVE:
                continue

            # Checking split_k from 50 to (length_of_candidate - 50) so both segments are at least 50 nucleotides
            for split_k in range(MIN_SEG_LEN, length_of_candidate - MIN_SEG_LEN + 1):
                left_match = prefix_left_matches[split_k]
                if left_match * 100 < MIN_SEG_IDENTITY * split_k:
                    continue
                right_match = right_total - prefix_right_matches[split_k]
                if right_match * 100 < MIN_SEG_IDENTITY * (length_of_candidate - split_k):
                    continue
                if left_over_right_info[split_k] < MIN_INFORMATIVE:
                    continue
                if (total_right_over_left_info - right_over_left_info[split_k]) < MIN_INFORMATIVE:
                    continue

                split_2_score = left_match + right_match

                # Exact early exit: any valid split >= S1 + 6 guarantees the candidate is chimeric
                if split_2_score >= s2_chimera_target:
                    return True

                if best_two_parent_score is None or split_2_score > best_two_parent_score:
                    best_two_parent_score = split_2_score

    # 3. Three-Parent Score (S3): best valid 3-segment split with 3 strictly distinct parents
    # Always evaluated even when no qualifying S2 is found
    # Needs to take into account three distinct parents now
    # Segments are [0, first_split_k) for the left parent, [first_split_k, second_split_k) for the middle
    # parent and [second_split_k, length_of_candidate) for the right parent
    if num_parents < 3 or length_of_candidate < 3 * MIN_SEG_LEN:
        return False

    # Exact minimum score required for a valid 3-parent explanation to classify as chimeric:
    # S3 - S1 >= 12 AND (when a valid S2 exists) S3 - S2 >= 6
    s3_chimera_target = best_single_score + MIN_IMPROVEMENT_S3_S1
    if best_two_parent_score is not None:
        s3_over_s2_target = best_two_parent_score + MIN_IMPROVEMENT_S3_S2
        if s3_over_s2_target > s3_chimera_target:
            s3_chimera_target = s3_over_s2_target

    # Pre-filter valid first splits (left segment) and second splits (right segment) meeting >= 95% identity
    valid_first_splits = [
        [first_split_k for first_split_k in range(MIN_SEG_LEN, length_of_candidate - 2 * MIN_SEG_LEN + 1)
         if prefix_sums[p][first_split_k] * 100 >= MIN_SEG_IDENTITY * first_split_k]
        for p in range(num_parents)
    ]
    valid_second_splits = [
        [second_split_k for second_split_k in range(2 * MIN_SEG_LEN, length_of_candidate - MIN_SEG_LEN + 1)
         if (prefix_sums[p][length_of_candidate] - prefix_sums[p][second_split_k]) * 100 >= MIN_SEG_IDENTITY * (length_of_candidate - second_split_k)]
        for p in range(num_parents)
    ]

    for left_parent in range(num_parents):
        if not valid_first_splits[left_parent]:
            continue
        prefix_left_matches = prefix_sums[left_parent]

        for middle_parent in range(num_parents):
            if middle_parent == left_parent:
                continue
            left_over_middle_info = informative_match_prefix[left_parent][middle_parent]
            # Keep only first_split_k values where left segment [0, first_split_k) has >= 3 informative matches over the middle parent
            first_split_list = [
                first_split_k for first_split_k in valid_first_splits[left_parent]
                if left_over_middle_info[first_split_k] >= MIN_INFORMATIVE
            ]
            if not first_split_list:
                continue

            earliest_first_split = first_split_list[0]
            prefix_middle_matches = prefix_sums[middle_parent]
            middle_over_left_info = informative_match_prefix[middle_parent][left_parent]

            # Algebraic decomposition: split_3_score(k1, k2) = left_gain(k1) + right_gain(k2)
            # where left_gain(k1) = prefix_left_matches[k1] - prefix_middle_matches[k1]
            left_gains = [
                prefix_left_matches[first_split_k] - prefix_middle_matches[first_split_k]
                for first_split_k in first_split_list
            ]
            max_left_gain = max(left_gains)

            for right_parent in range(num_parents):
                # Enforce three strictly distinct parents (left_parent != middle_parent != right_parent != left_parent)
                if right_parent == left_parent or right_parent == middle_parent or not valid_second_splits[right_parent]:
                    continue

                right_over_middle_info = informative_match_prefix[right_parent][middle_parent]
                total_right_over_middle_info = right_over_middle_info[length_of_candidate]
                # Keep only second_split_k values where right segment [second_split_k, length_of_candidate) has >= 3 informative matches over the middle parent
                second_split_list = [
                    second_split_k for second_split_k in valid_second_splits[right_parent]
                    if second_split_k >= earliest_first_split + MIN_SEG_LEN
                    and (total_right_over_middle_info - right_over_middle_info[second_split_k]) >= MIN_INFORMATIVE
                ]
                if not second_split_list:
                    continue

                latest_second_split = second_split_list[-1]
                middle_over_right_info = informative_match_prefix[middle_parent][right_parent]

                # Quick O(1) prune: can the middle parent possibly support both transitions anywhere in [earliest_first_split, latest_second_split)?
                if (middle_over_left_info[latest_second_split] - middle_over_left_info[earliest_first_split]) < MIN_INFORMATIVE:
                    continue
                if (middle_over_right_info[latest_second_split] - middle_over_right_info[earliest_first_split]) < MIN_INFORMATIVE:
                    continue

                prefix_right_matches = prefix_sums[right_parent]
                right_total = prefix_right_matches[length_of_candidate]
                num_second_splits = len(second_split_list)

                # Compute right_gain(k2) = prefix_middle_matches[k2] - prefix_right_matches[k2] + right_total
                # and suffix maximums for exact O(1) branch-and-bound pruning
                right_gains = [
                    prefix_middle_matches[second_split_k] - prefix_right_matches[second_split_k] + right_total
                    for second_split_k in second_split_list
                ]
                suffix_max_right_gain = [0] * num_second_splits
                running_max = right_gains[-1]
                suffix_max_right_gain[-1] = running_max
                for idx in range(num_second_splits - 2, -1, -1):
                    val = right_gains[idx]
                    if val > running_max:
                        running_max = val
                    suffix_max_right_gain[idx] = running_max

                # Exact triple-level prune: skip entire (left, middle, right) if no pair can reach target
                if max_left_gain + suffix_max_right_gain[0] < s3_chimera_target:
                    continue

                start_index = 0

                for first_idx, first_split_k in enumerate(first_split_list):
                    min_needed_second_split = first_split_k + MIN_SEG_LEN
                    while start_index < num_second_splits and second_split_list[start_index] < min_needed_second_split:
                        start_index += 1
                    if start_index >= num_second_splits:
                        break

                    # Exact row-level prune: skip inner loop if best remaining right_gain still falls short
                    left_gain = left_gains[first_idx]
                    if left_gain + suffix_max_right_gain[start_index] < s3_chimera_target:
                        continue

                    middle_over_left_before_split = middle_over_left_info[first_split_k]
                    middle_over_right_before_split = middle_over_right_info[first_split_k]
                    # Since info prefix sums are non-decreasing, if even latest_second_split fails, larger first_split_k will too
                    if (middle_over_left_info[latest_second_split] - middle_over_left_before_split) < MIN_INFORMATIVE:
                        break
                    if (middle_over_right_info[latest_second_split] - middle_over_right_before_split) < MIN_INFORMATIVE:
                        break

                    middle_matches_before_split = prefix_middle_matches[first_split_k]

                    for index in range(start_index, num_second_splits):
                        # Fast score check before validating middle segment constraints
                        if left_gain + right_gains[index] < s3_chimera_target:
                            continue

                        second_split_k = second_split_list[index]
                        middle_match = prefix_middle_matches[second_split_k] - middle_matches_before_split
                        if middle_match * 100 < MIN_SEG_IDENTITY * (second_split_k - first_split_k):
                            continue
                        if (middle_over_left_info[second_split_k] - middle_over_left_before_split) < MIN_INFORMATIVE:
                            continue
                        if (middle_over_right_info[second_split_k] - middle_over_right_before_split) < MIN_INFORMATIVE:
                            continue

                        # Exact early exit: found a valid 3-parent explanation meeting all thresholds
                        return True

    return False


# NEW: Stage 3 driver — evaluates OTUs in descending abundance order, outputs in creation order
# Needs to decide the order of checking a candidate and pick the valid eligible parents
def detect_chimeras(substitution_matrix, clustered_data):
    # Track original OTU creation index so output files preserve .clustered.fna order
    indexed_otus = list(enumerate(clustered_data))

    # Evaluate in descending order of OTU abundance; ties preserve OTU creation order
    # Creates the OTU evaluation order
    eval_order = sorted(indexed_otus, key=lambda item: (-item[1][3], item[0]))

    # For the results
    retained_nonchimeric = []  # List of (creation_idx, record)
    chimeric_records = []      # List of (creation_idx, record)

    for creation_idx, record in eval_order:
        # Gets the details for the single candidate being analyzed
        cand_len = record[1]
        cand_seq = record[2]
        cand_size = record[3]

        # Eligible parents: already retained nonchimeric AND abundance >= 2 * candidate abundance
        eligible_parents = [
            parent_rec for _, parent_rec in retained_nonchimeric
            if parent_rec[3] >= 2 * cand_size
        ]

        # Rule from the PDF to rule out non chimeric
        if not eligible_parents:
            retained_nonchimeric.append((creation_idx, record))
            continue

        # Compute positional match profiles against each eligible parent using Smith-Waterman
        profiles = [
            smith_waterman_match_profile(substitution_matrix, cand_seq, parent_rec[2])
            for parent_rec in eligible_parents
        ]

        # Sorting logic again
        if is_candidate_chimeric(cand_len, profiles):
            chimeric_records.append((creation_idx, record))
        else:
            retained_nonchimeric.append((creation_idx, record))

    # Restore relative order from <prefix>.clustered.fna
    # Needs to be ordered by the index of their creation
    chimeric_records.sort(key=lambda item: item[0])
    retained_nonchimeric.sort(key=lambda item: item[0])

    return (
        [rec for _, rec in chimeric_records],
        [rec for _, rec in retained_nonchimeric],
    )


# =============================================================================
# STAGE 4: DISTANCE MATRIX & WEIGHTED FITCH-MARGOLIASH TREE (MODIFIED ASSIGNMENT #4)
# =============================================================================

# REUSED (from Assignment #4): Calculate pairwise distance table and normalize scores
# Using k as 10 from the assignment 4
def calculate_distances(substitution_matrix, data, k=10.0):
    n = len(data)
    distances = {}

    # Extract the lowest and highest possible scores for standard symbols ignoring gaps
    base_scores = [v for key, v in substitution_matrix.items() if '-' not in key and 'X' not in key]
    min_score_val = min(base_scores)
    max_score_val = max(base_scores)

    # Diagonal is 0.0
    for i in range(n):
        distances[(i, i)] = 0.0

    # Goes through all possible sequence combinations and does all v all global alignment
    for i in range(n):
        for j in range(i + 1, n):
            seq1 = data[i][2]
            seq2 = data[j][2]

            # Get score from alignment
            _, _, score = needleman_wunsch(substitution_matrix, seq1, seq2, score_only=True)

            # Normalization using the length of the longest sequence in the pair
            L = max(len(seq1), len(seq2))
            s_max = max_score_val * L
            s_min = min_score_val * L

            # Getting distance scores
            s_n = (score - s_min) / (s_max - s_min)
            # Guard against domain error if score <= s_min
            if s_n <= 0.0:
                s_n = 1e-12
            d = -k * math.log(s_n)
            if d == 0.0:
                d = 0.0  # Avoid '-0.0'

            distances[(i, j)] = d
            distances[(j, i)] = d

    # Return normalized distances
    return distances


# NEW: Write <prefix>.dist.tsv using clean sequence IDs and distances truncated to 6 decimals
def write_distance_matrix(filepath, data, distances):
    seq_ids = [get_clean_id(rec[0]) for rec in data]
    n = len(seq_ids)

    with open(filepath, 'w') as outfile:
        outfile.write("ID\t" + "\t".join(seq_ids) + "\n")
        for i in range(n):
            row_vals = [format_truncated_six(distances[(i, j)]) for j in range(n)]
            outfile.write(seq_ids[i] + "\t" + "\t".join(row_vals) + "\n")


# NEW: Lightweight tree node for Fitch-Margoliash weighted Newick serialization
class TreeNode:
    def __init__(self, label=None, children=None):
        self.label = label            # Sequence ID string for leaves; None for internal nodes
        self.children = children or []  # List of (TreeNode, branch_length) tuples


# NEW: Recursive Newick serializer
# Uses recursion to translate the newick tree to text
def serialize_newick(node):
    if not node.children:
        return node.label
    parts = []
    for child, length in node.children:
        parts.append(f"{serialize_newick(child)}:{length:.6f}")
    return "(" + ",".join(parts) + ")"


# NEW: Write <prefix>.tree.nwk
def write_newick_tree(filepath, root):
    with open(filepath, 'w') as outfile:
        if root is not None:
            outfile.write(serialize_newick(root) + ";\n")


# MODIFIED (from Assignment #4): Builds BOTH Feng-Doolittle merge_order AND weighted FM tree
# Copies `distances` so the original pairwise matrix stays intact; keeps exact Assignment #4 tie-breaking
def build_guide_tree(distances, data):
    num_seqs = len(data)
    seq_ids = [get_clean_id(rec[0]) for rec in data]

    if num_seqs == 0:
        return [], None
    if num_seqs == 1:
        return [], TreeNode(label=seq_ids[0])

    # Work on a copy so Stage 4's original pairwise distance matrix is not mutated
    dist = dict(distances)

    # Storing the sequences in clusters to loop through and guide the merge order for performing alignment again
    # Dictionary index of clusters will serve to reference the different sequences in order
    clusters = {i: [i] for i in range(num_seqs)}
    nodes = {i: TreeNode(label=seq_ids[i]) for i in range(num_seqs)}
    heights = {i: 0.0 for i in range(num_seqs)}  # Average distance from internal node to its leaves

    remaining_sequences = list(range(num_seqs))
    merge_order = []
    next_cluster_id = num_seqs

    # Base case for exactly 2 sequences
    if num_seqs == 2:
        d_01 = dist[(0, 1)]
        merge_order.append((0, 1))
        root = TreeNode(children=[(nodes[0], d_01 / 2.0), (nodes[1], d_01 / 2.0)])
        return merge_order, root

    # Helper to select the closest pair with Assignment #4's exact appearance-order tie-breaking
    def find_closest_pair(active_ids):
        min_dist = float('inf')
        best_pair = None

        for i in range(len(active_ids)):
            for j in range(i + 1, len(active_ids)):
                p1, p2 = active_ids[i], active_ids[j]
                d = dist[(p1, p2)]

                if d < min_dist:
                    min_dist = d
                    best_pair = (p1, p2)

                # Tie breaking in case we have matching minimum distances to obey the order in which they appear
                elif d == min_dist:
                    current_sequence_index = tuple(sorted([clusters[p1][0], clusters[p2][0]]))
                    best_sequence_index = tuple(sorted([clusters[best_pair[0]][0], clusters[best_pair[1]][0]]))

                    if current_sequence_index < best_sequence_index:
                        best_pair = (p1, p2)

        p1, p2 = best_pair
        # Maintain order so the earlier sequence is always processed first
        if clusters[p2][0] < clusters[p1][0]:
            p1, p2 = p2, p1
        return p1, p2

    # Iteratively merge closest pairs while more than 3 active clusters remain
    while len(remaining_sequences) > 3:
        pair1, pair2 = find_closest_pair(remaining_sequences)
        others = [r for r in remaining_sequences if r != pair1 and r != pair2]

        # Leaf-weighted outgroup averages over all remaining original taxa
        total_other_leaves = sum(len(clusters[r]) for r in others)
        d_ab = dist[(pair1, pair2)]
        d_ac = sum(dist[(pair1, r)] * len(clusters[r]) for r in others) / total_other_leaves
        d_bc = sum(dist[(pair2, r)] * len(clusters[r]) for r in others) / total_other_leaves

        a = (d_ab + d_ac - d_bc) / 2.0
        b = (d_ab + d_bc - d_ac) / 2.0

        # Subtract existing leaf-weighted subtree heights to get direct edge lengths
        branch_1 = a - heights[pair1]
        branch_2 = b - heights[pair2]

        merge_order.append((pair1, pair2))

        new_id = next_cluster_id
        next_cluster_id += 1
        n1, n2 = len(clusters[pair1]), len(clusters[pair2])
        clusters[new_id] = sorted(clusters[pair1] + clusters[pair2])
        nodes[new_id] = TreeNode(children=[(nodes[pair1], branch_1), (nodes[pair2], branch_2)])

        # Exact leaf-weighted average distance from the new internal node to all leaves in the cluster
        heights[new_id] = (n1 * a + n2 * b) / (n1 + n2)

        # Leaf-weighted cluster distance update (exact average over all original leaf pairs)
        for r in others:
            new_d = (n1 * dist[(pair1, r)] + n2 * dist[(pair2, r)]) / (n1 + n2)
            dist[(new_id, r)] = new_d
            dist[(r, new_id)] = new_d

        remaining_sequences.remove(pair1)
        remaining_sequences.remove(pair2)
        remaining_sequences.append(new_id)

    # Final 3-cluster step: resolve the last 3 remaining clusters with exact 3-group FM equations
    pair1, pair2 = find_closest_pair(remaining_sequences)
    third = [r for r in remaining_sequences if r != pair1 and r != pair2][0]

    # Record final two merges in merge_order for Stage 5 Feng-Doolittle progressive alignment
    merge_order.append((pair1, pair2))
    new_id = next_cluster_id
    clusters[new_id] = sorted(clusters[pair1] + clusters[pair2])
    if clusters[third][0] < clusters[new_id][0]:
        merge_order.append((third, new_id))
    else:
        merge_order.append((new_id, third))

    # Solve 3-group Fitch-Margoliash branch lengths for the unrooted trifurcation
    d_12 = dist[(pair1, pair2)]
    d_13 = dist[(pair1, third)]
    d_23 = dist[(pair2, third)]

    a = (d_12 + d_13 - d_23) / 2.0
    b = (d_12 + d_23 - d_13) / 2.0
    c = (d_13 + d_23 - d_12) / 2.0

    branch_1 = a - heights[pair1]
    branch_2 = b - heights[pair2]
    branch_3 = c - heights[third]

    root = TreeNode(
        children=[
            (nodes[pair1], branch_1),
            (nodes[pair2], branch_2),
            (nodes[third], branch_3),
        ]
    )

    return merge_order, root


# =============================================================================
# STAGE 5: FENG-DOOLITTLE MULTIPLE SEQUENCE ALIGNMENT (REUSED FROM ASSIGNMENT #4)
# =============================================================================

# REUSED (from Assignment #4): Helper function to propagate the dash to the other sequences
def propagate_gaps(original_seq, aligned_reference):
    seq_iteration = iter(original_seq)
    # Inserts "-" if the reference has a gap, otherwise pulls the next character from the original sequence
    return "".join('-' if char == '-' else next(seq_iteration) for char in aligned_reference)


# REUSED (from Assignment #4): Do progressive alignment and perform Feng-Doolittle according to guide tree
def progressive_alignment(substitution_matrix, data, merge_order):
    if not data:
        return {}

    # Initialize each sequence as its own isolated MSA
    alignments = {i: {i: data[i][2]} for i in range(len(data))}

    # Reference sequences using their list order
    for sequence_idx_1, sequence_idx_2 in merge_order:
        msa1 = alignments[sequence_idx_1]
        msa2 = alignments[sequence_idx_2]

        # Replace "-" with "X" temporarily for matrix scoring
        temp_msa1 = {k: v.replace('-', 'X') for k, v in msa1.items()}
        temp_msa2 = {k: v.replace('-', 'X') for k, v in msa2.items()}

        max_score = -float('inf')
        winning_pair = None
        best_sequence_index = None

        # Keeping sorted keys outside the loops to make it faster
        sorted_keys1 = sorted(temp_msa1.keys())
        sorted_keys2 = sorted(temp_msa2.keys())

        # In case there's only one sequence in each msa we skip the scoring for efficiency
        if len(sorted_keys1) == 1 and len(sorted_keys2) == 1:
            winning_pair = (sorted_keys1[0], sorted_keys2[0])

        else:
            # Compare every sequence in msa1 against every sequence in msa2
            # Only get the scores from needleman_wunsch to decide which sequence is the best
            for k1 in sorted_keys1:
                for k2 in sorted_keys2:
                    if k1 < k2:
                        _, _, score = needleman_wunsch(
                            substitution_matrix, temp_msa1[k1], temp_msa2[k2], score_only=True
                        )
                    else:
                        _, _, score = needleman_wunsch(
                            substitution_matrix, temp_msa2[k2], temp_msa1[k1], score_only=True
                        )

                    current_sequence_index = tuple(sorted([k1, k2]))

                    # Decide the max score and best sequence amongst the different MSAs
                    if score > max_score or (score == max_score and current_sequence_index < best_sequence_index):
                        max_score = score
                        best_sequence_index = current_sequence_index
                        winning_pair = (k1, k2)

        # Getting full alignment from Needleman-Wunsch based on the winning pair with traceback
        win_k1, win_k2 = winning_pair
        if win_k1 < win_k2:
            best_align1, best_align2, _ = needleman_wunsch(
                substitution_matrix, temp_msa1[win_k1], temp_msa2[win_k2], score_only=False
            )
        else:
            best_align2, best_align1, _ = needleman_wunsch(
                substitution_matrix, temp_msa2[win_k2], temp_msa1[win_k1], score_only=False
            )

        # Propagate the gaps from the winning pair to all sequences in both msas using the helper function
        new_msa1 = {k: propagate_gaps(seq, best_align1) for k, seq in msa1.items()}
        new_msa2 = {k: propagate_gaps(seq, best_align2) for k, seq in msa2.items()}

        # Combine the synchronized alignments into a new unified cluster
        new_id = max(alignments.keys()) + 1
        alignments[new_id] = {**new_msa1, **new_msa2}

    final_cluster_id = max(alignments.keys())
    return alignments[final_cluster_id]


# REUSED (from Assignment #4): Sum of pairs calculation
def calculate_sum_of_pairs(substitution_matrix, final_msa):
    if len(final_msa) < 2:
        return 0

    score = 0
    sequences = [final_msa[k] for k in sorted(final_msa.keys())]
    num_seqs = len(sequences)
    length = len(sequences[0])

    # Calculate substitution scores for every unique pair of sequences across all columns
    for col in range(length):
        for i in range(num_seqs):
            char1 = sequences[i][col]
            for j in range(i + 1, num_seqs):
                char2 = sequences[j][col]
                score += substitution_matrix[(char1, char2)]

    return score


# =============================================================================
# PIPELINE ORCHESTRATION
# =============================================================================

def main():
    # Validate CLI arguments and read inputs
    args = parse_arguments()
    prefix = args.output
    substitution_matrix = read_substitution_matrix_file(args.inputmatrix)
    raw_data = read_fasta_file(args.input)

    # Stage 1: FASTA Reading and Sorting -> <prefix>.sorted.fna
    sorted_data = sort_sequences(raw_data)
    write_fasta_file(prefix + ".sorted.fna", sorted_data, include_size=False)

    # Stage 2: 97% OTU Clustering -> <prefix>.clustered.fna
    clustered_data = cluster_otus(substitution_matrix, sorted_data, identity_threshold=97)
    write_fasta_file(prefix + ".clustered.fna", clustered_data, include_size=True)

    # Stage 3: Chimera Detection and Filtering -> <prefix>.chimeric.fna & <prefix>.nonchimeric.fna
    chimeric_data, nonchimeric_data = detect_chimeras(substitution_matrix, clustered_data)
    write_fasta_file(prefix + ".chimeric.fna", chimeric_data, include_size=True)
    write_fasta_file(prefix + ".nonchimeric.fna", nonchimeric_data, include_size=True)

    # Stage 4: Pairwise Distance Matrix & Weighted Fitch-Margoliash Tree -> .dist.tsv & .tree.nwk
    distances = calculate_distances(substitution_matrix, nonchimeric_data, k=10.0)
    write_distance_matrix(prefix + ".dist.tsv", nonchimeric_data, distances)

    merge_order, tree_root = build_guide_tree(distances, nonchimeric_data)
    write_newick_tree(prefix + ".tree.nwk", tree_root)

    # Stage 5: Feng-Doolittle Multiple Sequence Alignment -> <prefix>.msa.fna
    final_msa = progressive_alignment(substitution_matrix, nonchimeric_data, merge_order)
    final_score = calculate_sum_of_pairs(substitution_matrix, final_msa)

    # Rebuild 4-tuples with aligned sequences so original headers and ; size=N are preserved
    msa_records = [
        (nonchimeric_data[i][0], len(final_msa[i]), final_msa[i], nonchimeric_data[i][3])
        for i in sorted(final_msa.keys())
    ]
    write_fasta_file(prefix + ".msa.fna", msa_records, include_size=True, score=final_score)


if __name__ == "__main__":
    main()