#!/usr/bin/env python3
"""
BLAST Oligo Analyzer Module

A self-contained module for performing NCBI BLAST searches followed by
oligo alignment analysis. Designed to be imported and called as a function
from other programs.

Dependencies:
    - biopython (Bio)

Usage:
    from blast_oligo_analyzer import run_blast_oligo_analysis
    
    result = run_blast_oligo_analysis(
        email="user@example.com",
        tax_id="12345",
        date_from="2020/01/01",
        date_to="2024/12/31",
        reference_sequence="ATCGATCG...",
        oligos=[{"id": "FWD", "sequence": "ATCG"}, {"id": "REV", "sequence": "GCTA"}],
        blast_identity=70.0,
        blast_coverage=50.0,
        ...
    )
"""

import re
import time
import threading
from datetime import datetime
from typing import Optional, Callable
from dataclasses import dataclass

# Biopython imports
try:
    from Bio.Blast import NCBIWWW, NCBIXML
    from Bio import Entrez, Align
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
except ImportError as e:
    raise ImportError(
        "Biopython is required. Install with: pip install biopython"
    ) from e


# =============================================================================
# IUPAC Ambiguity Code Support
# =============================================================================

IUPAC_CODES = {
    'A': {'A'},
    'C': {'C'},
    'G': {'G'},
    'T': {'T'},
    'U': {'T'},  # Treat U as T
    'R': {'A', 'G'},
    'Y': {'C', 'T'},
    'S': {'G', 'C'},
    'W': {'A', 'T'},
    'K': {'G', 'T'},
    'M': {'A', 'C'},
    'B': {'C', 'G', 'T'},
    'D': {'A', 'G', 'T'},
    'H': {'A', 'C', 'T'},
    'V': {'A', 'C', 'G'},
    'N': {'A', 'C', 'G', 'T'},
}

# All valid sequence characters (for validation)
VALID_BASES = set(IUPAC_CODES.keys())


def bases_match(ref_base: str, oligo_base: str) -> bool:
    """
    Check if two bases match, considering IUPAC ambiguity codes.
    
    Uses asymmetric matching rules:
    - 'N' in the reference sequence is NEVER a match (unknown base in reference
      should not be counted as compatible)
    - 'N' in the oligo sequence matches ANY valid base (oligo wildcards match
      everything)
    
    Args:
        ref_base: Base from the reference/target sequence (first argument)
        oligo_base: Base from the oligo/query sequence (second argument)
        
    Returns:
        True if bases are compatible (have overlapping possibilities),
        with special handling for N as described above
    """
    ref_base = ref_base.upper()
    oligo_base = oligo_base.upper()
    
    # Rule 1: N in reference is NEVER a match
    if ref_base == 'N':
        return False
    
    # Rule 2: N in oligo matches any valid base in reference
    if oligo_base == 'N':
        # Return True if ref_base is a valid nucleotide
        return ref_base in IUPAC_CODES
    
    # Standard IUPAC matching for all other cases
    set1 = IUPAC_CODES.get(ref_base, set())
    set2 = IUPAC_CODES.get(oligo_base, set())
    return bool(set1 & set2)


# =============================================================================
# Sequence Validation and Formatting
# =============================================================================

def validate_and_format_sequence(sequence: str) -> tuple[bool, str, str]:
    """
    Validate and format a DNA sequence.
    
    Performs:
        - Removes whitespace (spaces, tabs, newlines)
        - Converts to uppercase
        - Validates that all characters are valid DNA bases or IUPAC ambiguity codes
    
    Args:
        sequence: Raw sequence string
        
    Returns:
        Tuple of (is_valid, formatted_sequence, error_message)
    """
    # Remove all whitespace
    formatted = re.sub(r'\s+', '', sequence)
    
    # Convert to uppercase
    formatted = formatted.upper()
    
    # Check for empty sequence
    if not formatted:
        return False, "", "Sequence is empty after formatting"
    
    # Validate characters
    invalid_chars = set()
    for char in formatted:
        if char not in VALID_BASES:
            invalid_chars.add(char)
    
    if invalid_chars:
        return False, formatted, f"Invalid characters in sequence: {', '.join(sorted(invalid_chars))}"
    
    return True, formatted, ""


def validate_oligos(oligos: list) -> tuple[bool, list, str]:
    """
    Validate and format oligo input.
    
    Args:
        oligos: List of oligo dictionaries with 'id' and 'sequence' keys
        
    Returns:
        Tuple of (is_valid, formatted_oligos, error_message)
    """
    if not oligos:
        return False, [], "Oligos list is empty"
    
    if not isinstance(oligos, list):
        return False, [], "Oligos must be a list"
    
    formatted_oligos = []
    errors = []
    
    for i, oligo in enumerate(oligos):
        if not isinstance(oligo, dict):
            errors.append(f"Oligo at index {i} is not a dictionary")
            continue
            
        if 'id' not in oligo:
            errors.append(f"Oligo at index {i} missing 'id' field")
            continue
            
        if 'sequence' not in oligo:
            errors.append(f"Oligo at index {i} missing 'sequence' field")
            continue
        
        oligo_id = str(oligo['id']).strip()
        if not oligo_id:
            errors.append(f"Oligo at index {i} has empty 'id'")
            continue
        
        is_valid, formatted_seq, err_msg = validate_and_format_sequence(oligo['sequence'])
        if not is_valid:
            errors.append(f"Oligo '{oligo_id}': {err_msg}")
            continue
        
        formatted_oligos.append({
            'id': oligo_id,
            'sequence': formatted_seq
        })
    
    if errors:
        return False, [], "; ".join(errors)
    
    return True, formatted_oligos, ""


# =============================================================================
# Alignment Functions
# =============================================================================

def get_reverse_complement(sequence: str) -> str:
    """Get reverse complement of a DNA sequence."""
    return str(Seq(sequence).reverse_complement())


def create_aligner(
    mode: str = "local",
    match_score: float = 2.0,
    mismatch_score: float = -1.0,
    open_gap_score: float = -2.0,
    extend_gap_score: float = -0.5
) -> Align.PairwiseAligner:
    """
    Create and configure a PairwiseAligner.
    
    Args:
        mode: Alignment mode ('local' or 'global')
        match_score: Score for matching bases
        mismatch_score: Score for mismatching bases
        open_gap_score: Penalty for opening a gap
        extend_gap_score: Penalty for extending a gap
        
    Returns:
        Configured PairwiseAligner instance
    """
    aligner = Align.PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = match_score
    aligner.mismatch_score = mismatch_score
    aligner.open_gap_score = open_gap_score
    aligner.extend_gap_score = extend_gap_score
    return aligner


def get_best_alignment(
    aligner: Align.PairwiseAligner,
    target_sequence: str,
    oligo_seq: str
) -> tuple:
    """
    Try both sense and antisense orientations and return the best alignment.
    
    Args:
        aligner: Configured PairwiseAligner
        target_sequence: Target sequence to align against
        oligo_seq: Oligo sequence to align
        
    Returns:
        Tuple of (alignment, orientation, aligned_oligo_seq)
        - orientation is 'sense' or 'antisense'
        - aligned_oligo_seq is the oligo sequence used (original or RC)
    """
    target_seq = target_sequence.upper()
    oligo_seq = oligo_seq.upper()
    
    # Try original orientation (sense)
    alignments_sense = aligner.align(target_seq, oligo_seq)
    best_sense = alignments_sense[0] if len(alignments_sense) > 0 else None
    
    # Try reverse complement (antisense)
    oligo_rc = get_reverse_complement(oligo_seq)
    alignments_antisense = aligner.align(target_seq, oligo_rc)
    best_antisense = alignments_antisense[0] if len(alignments_antisense) > 0 else None
    
    # Return the better scoring alignment
    if best_sense and best_antisense:
        if best_sense.score >= best_antisense.score:
            return (best_sense, 'sense', oligo_seq)
        else:
            return (best_antisense, 'antisense', oligo_rc)
    elif best_sense:
        return (best_sense, 'sense', oligo_seq)
    elif best_antisense:
        return (best_antisense, 'antisense', oligo_rc)
    else:
        return (None, None, None)


def is_valid_alignment(alignment, oligo_seq: str, min_coverage: float = 0.8) -> bool:
    """
    Check if alignment is valid based on coverage criteria.
    
    Args:
        alignment: Biopython alignment object
        oligo_seq: Original oligo sequence
        min_coverage: Minimum coverage threshold (0-1)
        
    Returns:
        True if alignment meets coverage criteria
    """
    if alignment is None:
        return False
    
    try:
        if not hasattr(alignment, 'aligned') or len(alignment.aligned) < 2:
            return False
        
        query_aligned = alignment.aligned[1]
        if len(query_aligned) == 0:
            return False
        
        aligned_length = sum(end - start for start, end in query_aligned)
        coverage = aligned_length / len(oligo_seq)
        
        return coverage >= min_coverage
    except (AttributeError, IndexError, TypeError):
        return False


def get_alignment_coverage(alignment, oligo_seq: str) -> float:
    """
    Calculate the coverage of the alignment.
    
    Args:
        alignment: Biopython alignment object
        oligo_seq: Original oligo sequence
        
    Returns:
        Coverage as a float between 0 and 1
    """
    try:
        if not hasattr(alignment, 'aligned') or len(alignment.aligned) < 2:
            return 0.0
        
        query_aligned = alignment.aligned[1]
        if len(query_aligned) == 0:
            return 0.0
        
        aligned_length = sum(end - start for start, end in query_aligned)
        return aligned_length / len(oligo_seq)
    except Exception:
        return 0.0


def generate_signature_with_indels(
    alignment,
    oligo_seq: str,
    original_oligo_seq: str,
    orientation: str
) -> Optional[tuple[str, int]]:
    """
    Build a fixed-width signature of length == len(original_oligo_seq),
    indexed by original oligo positions.
    
    Uses IUPAC ambiguity codes for match determination.
    
    Args:
        alignment: Biopython alignment object
        oligo_seq: The oligo sequence used in alignment (may be RC)
        original_oligo_seq: The original oligo sequence (for length reference)
        orientation: 'sense' or 'antisense'
        
    Returns:
        Tuple of (signature_string, mismatch_count) or None on failure
    """
    if alignment is None:
        return None
    
    try:
        if not hasattr(alignment, 'aligned') or len(alignment.aligned) < 2:
            return None
        
        t_blocks = alignment.aligned[0]  # Target blocks
        q_blocks = alignment.aligned[1]  # Query (oligo) blocks
        
        if len(t_blocks) == 0 or len(q_blocks) == 0:
            return None
        
        target_sequence = alignment.target
        query_sequence = alignment.query
        L = len(oligo_seq)
        
        # Initialize every oligo position as "not aligned"
        sig = ['-'] * L
        mismatches = 0
        
        # Fill aligned regions
        for (t_start, t_end), (q_start, q_end) in zip(t_blocks, q_blocks):
            block_len = min(t_end - t_start, q_end - q_start)
            for i in range(block_len):
                qi = q_start + i
                ti = t_start + i
                if 0 <= qi < L and 0 <= ti < len(target_sequence):
                    t_base = target_sequence[ti].upper()
                    q_base = query_sequence[qi].upper()
                    
                    # Use IUPAC-aware matching
                    if bases_match(t_base, q_base):
                        sig[qi] = '.'
                    else:
                        sig[qi] = t_base  # Show target base at mismatch
                        mismatches += 1
        
        # Count unaligned oligo bases ('-') as mismatches too
        mismatches += sig.count('-')
        
        signature = ''.join(sig)
        
        # If antisense, reverse the signature to match original oligo orientation
        if orientation == 'antisense':
            signature = signature[::-1]
        
        return signature, mismatches
    
    except Exception:
        return generate_simple_signature(alignment, oligo_seq, orientation)


def generate_simple_signature(
    alignment,
    oligo_seq: str,
    orientation: str,
    match_score: float = 2.0
) -> tuple[str, int]:
    """
    Fallback signature generation based on score estimation.
    
    Args:
        alignment: Biopython alignment object
        oligo_seq: Oligo sequence
        orientation: 'sense' or 'antisense'
        match_score: Match score used in aligner
        
    Returns:
        Tuple of (signature_string, mismatch_count)
    """
    try:
        L = len(oligo_seq)
        if not hasattr(alignment, 'score'):
            return "-" * L, L
        
        perfect_score = L * match_score
        actual_score = float(alignment.score)
        
        approx_matches = max(0, min(L, int(round(actual_score / match_score))))
        signature = "." * approx_matches + "-" * (L - approx_matches)
        mismatches = L - approx_matches
        
        # Reverse if antisense
        if orientation == 'antisense':
            signature = signature[::-1]
        
        return signature, mismatches
    
    except Exception:
        L = len(oligo_seq)
        return "-" * L, L


def analyze_sequence(
    aligner: Align.PairwiseAligner,
    sequence_record: SeqRecord,
    oligo_list: list,
    min_coverage: float = 0.8
) -> tuple[dict, int, int]:
    """
    Analyze a sequence against all oligos.
    
    Args:
        aligner: Configured PairwiseAligner
        sequence_record: SeqRecord to analyze
        oligo_list: List of oligo dicts with 'id' and 'sequence'
        min_coverage: Minimum coverage for valid alignment
        
    Returns:
        Tuple of (oligo_results_dict, matched_count, total_mismatches)
    """
    current_seq = str(sequence_record.seq).upper()
    oligo_results = {}
    total_matched = 0
    total_mismatches = 0
    
    for oligo in oligo_list:
        oligo_id = oligo['id']
        oligo_seq = oligo['sequence']
        
        try:
            alignment, orientation, actual_oligo = get_best_alignment(
                aligner, current_seq, oligo_seq
            )
            
            if alignment and is_valid_alignment(alignment, actual_oligo, min_coverage):
                signature_result = generate_signature_with_indels(
                    alignment, actual_oligo, oligo_seq, orientation
                )
                
                if signature_result and len(signature_result) == 2:
                    signature, mismatches = signature_result
                    oligo_results[oligo_id] = {
                        'matched': True,
                        'orientation': orientation,
                        'signature': signature,
                        'mismatches': mismatches,
                        'score': getattr(alignment, 'score', 0),
                        'coverage': get_alignment_coverage(alignment, actual_oligo)
                    }
                    total_matched += 1
                    total_mismatches += mismatches
                else:
                    oligo_results[oligo_id] = {
                        'matched': False,
                        'reason': 'signature_generation_failed'
                    }
            else:
                reason = 'no_alignment' if not alignment else 'low_coverage'
                oligo_results[oligo_id] = {'matched': False, 'reason': reason}
                
        except Exception as e:
            oligo_results[oligo_id] = {
                'matched': False,
                'reason': f'error: {str(e)[:50]}'
            }
    
    return oligo_results, total_matched, total_mismatches


# =============================================================================
# BLAST Functions with Timeout Support
# =============================================================================

@dataclass
class BlastResult:
    """Container for BLAST results or error."""
    success: bool
    records: Optional[list] = None
    error: Optional[str] = None


def _run_blast_thread(
    sequence: str,
    tax_id: str,
    date_from: str,
    date_to: str,
    result_container: list
):
    """
    Thread worker for BLAST query.
    
    Args:
        sequence: Query sequence
        tax_id: Taxonomy ID
        date_from: Start date (YYYY/MM/DD)
        date_to: End date (YYYY/MM/DD)
        result_container: List to store result (thread-safe communication)
    """
    try:
        entrez_query = f"txid{tax_id}[ORGN] AND {date_from}:{date_to}[PDAT]"
        
        result_handle = NCBIWWW.qblast(
            program="blastn",
            database="core_nt",
            sequence=sequence,
            hitlist_size=20000,
            expect=10.0,
            word_size=11,
            entrez_query=entrez_query
        )
        
        blast_records = NCBIXML.parse(result_handle)
        blast_record = next(blast_records)
        
        result_container.append(BlastResult(success=True, records=blast_record))
        
    except Exception as e:
        result_container.append(BlastResult(success=False, error=str(e)))


def run_blast_with_timeout(
    sequence: str,
    tax_id: str,
    date_from: str,
    date_to: str,
    timeout_seconds: int = 300,
    poll_interval: int = 10
) -> BlastResult:
    """
    Run BLAST query with timeout.
    
    Args:
        sequence: Query sequence
        tax_id: Taxonomy ID
        date_from: Start date (YYYY/MM/DD)
        date_to: End date (YYYY/MM/DD)
        timeout_seconds: Maximum wait time (default 300 = 5 minutes)
        poll_interval: How often to check for completion (minimum 10 seconds)
        
    Returns:
        BlastResult with success status and records or error
    """
    # Ensure minimum poll interval of 10 seconds
    poll_interval = max(10, poll_interval)
    
    result_container = []
    
    blast_thread = threading.Thread(
        target=_run_blast_thread,
        args=(sequence, tax_id, date_from, date_to, result_container)
    )
    blast_thread.daemon = True
    blast_thread.start()
    
    # Wait with timeout, checking at poll_interval
    elapsed = 0
    while elapsed < timeout_seconds:
        blast_thread.join(timeout=poll_interval)
        elapsed += poll_interval
        
        if not blast_thread.is_alive():
            break
    
    if blast_thread.is_alive():
        # Thread is still running - timeout occurred
        return BlastResult(
            success=False,
            error=f"BLAST query timed out after {timeout_seconds} seconds"
        )
    
    if result_container:
        return result_container[0]
    else:
        return BlastResult(success=False, error="BLAST query failed with unknown error")


# =============================================================================
# Main Analysis Function
# =============================================================================

def run_blast_oligo_analysis(
    email: str,
    tax_id: str,
    date_from: str,
    date_to: str,
    reference_sequence: str,
    oligos: list,
    blast_identity: float = 70.0,
    blast_coverage: float = 50.0,
    aligner_mode: str = "local",
    aligner_match_score: float = 2.0,
    aligner_mismatch_score: float = -1.0,
    aligner_open_gap_score: float = -2.0,
    aligner_extend_gap_score: float = -0.5,
    oligo_min_coverage: float = 0.8,
    min_oligos_matched: int = 1,
    blast_timeout: int = 300
) -> dict:
    """
    Perform NCBI BLAST search followed by oligo alignment analysis.
    
    Args:
        email: Email address for NCBI Entrez (required by NCBI)
        tax_id: NCBI Taxonomy ID for organism filtering
        date_from: Publication date range start (YYYY/MM/DD)
        date_to: Publication date range end (YYYY/MM/DD)
        reference_sequence: Reference/amplicon sequence (plain string)
        oligos: List of oligo dicts, each with 'id' and 'sequence' keys
                Example: [{"id": "FWD", "sequence": "ATCG"}, ...]
        blast_identity: Minimum identity percentage for BLAST filtering (0-100)
        blast_coverage: Minimum coverage percentage for BLAST filtering (0-100)
        aligner_mode: Pairwise aligner mode ('local' or 'global')
        aligner_match_score: Score for matching bases
        aligner_mismatch_score: Score for mismatching bases
        aligner_open_gap_score: Penalty for opening a gap
        aligner_extend_gap_score: Penalty for extending a gap
        oligo_min_coverage: Minimum coverage for oligo alignment (0-1)
        min_oligos_matched: Minimum number of oligos that must match
        blast_timeout: Timeout for BLAST query in seconds (default 300 = 5 min)
        
    Returns:
        Dictionary with structure:
        {
            "success": bool,
            "error": str or None,
            "statistics": {
                "total_blast_hits": int,
                "filtered_blast_hits": int,
                "sequences_aligned": int,
                "alignment_rate": float (percentage),
                "sequences_with_min_matches": int
            },
            "per_oligo_stats": {
                "<oligo_id>": {
                    "total_matches": int,
                    "sense_matches": int,
                    "antisense_matches": int,
                    "match_rate": float (percentage)
                },
                ...
            },
            "patterns": [
                {
                    "pattern": str,
                    "count": int,
                    "total_mismatches": int,
                    "matched_oligos": int,
                    "examples": [str, ...] (max 3 accessions)
                },
                ...
            ]
        }
    """
    # Initialize result structure
    result = {
        "success": False,
        "error": None,
        "statistics": {},
        "per_oligo_stats": {},
        "patterns": []
    }
    
    try:
        # =================================================================
        # Input Validation
        # =================================================================
        
        # Validate email
        if not email or not isinstance(email, str):
            result["error"] = "Email address is required"
            return result
        
        email = email.strip()
        if not re.match(r'^[a-zA-Z0-9._%+-]+@[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}$', email):
            result["error"] = "Invalid email address format"
            return result
        
        # Validate tax_id
        if not tax_id or not str(tax_id).strip().isdigit():
            result["error"] = "Taxonomy ID must be a valid number"
            return result
        tax_id = str(tax_id).strip()
        
        # Validate dates
        try:
            datetime.strptime(date_from, "%Y/%m/%d")
        except ValueError:
            result["error"] = f"Invalid date_from format: {date_from}. Use YYYY/MM/DD"
            return result
        
        try:
            datetime.strptime(date_to, "%Y/%m/%d")
        except ValueError:
            result["error"] = f"Invalid date_to format: {date_to}. Use YYYY/MM/DD"
            return result
        
        # Validate and format reference sequence
        is_valid, formatted_ref, err_msg = validate_and_format_sequence(reference_sequence)
        if not is_valid:
            result["error"] = f"Invalid reference sequence: {err_msg}"
            return result
        
        # Validate and format oligos
        is_valid, formatted_oligos, err_msg = validate_oligos(oligos)
        if not is_valid:
            result["error"] = f"Invalid oligos: {err_msg}"
            return result
        
        # Validate numeric parameters
        if not (0 <= blast_identity <= 100):
            result["error"] = "blast_identity must be between 0 and 100"
            return result
        
        if not (0 <= blast_coverage <= 100):
            result["error"] = "blast_coverage must be between 0 and 100"
            return result
        
        if not (0 <= oligo_min_coverage <= 1):
            result["error"] = "oligo_min_coverage must be between 0 and 1"
            return result
        
        if aligner_mode not in ('local', 'global'):
            result["error"] = "aligner_mode must be 'local' or 'global'"
            return result
        
        # =================================================================
        # Setup
        # =================================================================
        
        # Set up Entrez email
        Entrez.email = email
        
        # Create aligner
        aligner = create_aligner(
            mode=aligner_mode,
            match_score=aligner_match_score,
            mismatch_score=aligner_mismatch_score,
            open_gap_score=aligner_open_gap_score,
            extend_gap_score=aligner_extend_gap_score
        )
        
        # =================================================================
        # Phase 1: BLAST Search
        # =================================================================
        
        blast_result = run_blast_with_timeout(
            sequence=formatted_ref,
            tax_id=tax_id,
            date_from=date_from,
            date_to=date_to,
            timeout_seconds=blast_timeout
        )
        
        if not blast_result.success:
            result["error"] = f"BLAST search failed: {blast_result.error}"
            return result
        
        blast_record = blast_result.records
        
        # =================================================================
        # Phase 2: Filter BLAST Results
        # =================================================================
        
        min_identity = blast_identity / 100.0
        min_coverage = blast_coverage / 100.0
        
        total_hits = len(blast_record.alignments)
        filtered_alignments = []
        
        for alignment in blast_record.alignments:
            for hsp in alignment.hsps:
                identity = hsp.identities / hsp.align_length
                coverage = hsp.align_length / blast_record.query_length
                
                if identity >= min_identity and coverage >= min_coverage:
                    filtered_alignments.append({
                        'alignment': alignment,
                        'hsp': hsp,
                        'identity': identity * 100,
                        'coverage': coverage * 100
                    })
        
        if not filtered_alignments:
            result["success"] = True
            result["statistics"] = {
                "total_blast_hits": total_hits,
                "filtered_blast_hits": 0,
                "sequences_aligned": 0,
                "alignment_rate": 0.0,
                "sequences_with_min_matches": 0
            }
            result["per_oligo_stats"] = {
                oligo['id']: {
                    "total_matches": 0,
                    "sense_matches": 0,
                    "antisense_matches": 0,
                    "match_rate": 0.0
                }
                for oligo in formatted_oligos
            }
            return result
        
        # Extract sequences
        sequences = []
        for align in filtered_alignments:
            hsp = align['hsp']
            seq_record = SeqRecord(
                Seq(hsp.sbjct),
                id=f"{align['alignment'].accession}_{hsp.sbjct_start}_{hsp.sbjct_end}",
                description=""
            )
            sequences.append(seq_record)
        
        # =================================================================
        # Phase 3: Oligo Analysis
        # =================================================================
        
        total_sequences = len(sequences)
        sequences_aligned = 0
        sequences_with_min_matches = 0
        alignment_dict = {}
        
        # Initialize per-oligo stats
        oligo_match_stats = {
            oligo['id']: {
                'total_matches': 0,
                'sense_matches': 0,
                'antisense_matches': 0
            }
            for oligo in formatted_oligos
        }
        
        for record in sequences:
            oligo_results, matched_count, total_mismatches = analyze_sequence(
                aligner, record, formatted_oligos, oligo_min_coverage
            )
            
            # Track if any oligo aligned
            any_matched = any(
                res.get('matched', False) for res in oligo_results.values()
            )
            if any_matched:
                sequences_aligned += 1
            
            # Update per-oligo statistics
            for oligo_id, results in oligo_results.items():
                if results.get('matched'):
                    oligo_match_stats[oligo_id]['total_matches'] += 1
                    if results['orientation'] == 'sense':
                        oligo_match_stats[oligo_id]['sense_matches'] += 1
                    else:
                        oligo_match_stats[oligo_id]['antisense_matches'] += 1
            
            # Aggregate patterns for sequences meeting minimum match criteria
            if matched_count >= min_oligos_matched:
                sequences_with_min_matches += 1
                
                signature_parts = []
                for oligo in formatted_oligos:
                    oligo_id = oligo['id']
                    if oligo_results[oligo_id].get('matched'):
                        res = oligo_results[oligo_id]
                        orientation_symbol = "(fwd)" if res['orientation'] == 'sense' else "(rev)"
                        signature_parts.append(f"{res['signature']}{orientation_symbol}")
                    else:
                        signature_parts.append("NO_MATCH")
                
                combined_signature = " | ".join(signature_parts)
                
                if combined_signature in alignment_dict:
                    alignment_dict[combined_signature]["count"] += 1
                    # Keep max 3 examples
                    if len(alignment_dict[combined_signature]["examples"]) < 3:
                        alignment_dict[combined_signature]["examples"].append(record.id)
                else:
                    alignment_dict[combined_signature] = {
                        "count": 1,
                        "total_mismatches": total_mismatches,
                        "matched_oligos": matched_count,
                        "examples": [record.id]
                    }
        
        # =================================================================
        # Build Result
        # =================================================================
        
        alignment_rate = (sequences_aligned / total_sequences * 100) if total_sequences > 0 else 0.0
        
        result["success"] = True
        result["statistics"] = {
            "total_blast_hits": total_hits,
            "filtered_blast_hits": len(filtered_alignments),
            "sequences_aligned": sequences_aligned,
            "alignment_rate": round(alignment_rate, 2),
            "sequences_with_min_matches": sequences_with_min_matches
        }
        
        result["per_oligo_stats"] = {
            oligo_id: {
                "total_matches": stats['total_matches'],
                "sense_matches": stats['sense_matches'],
                "antisense_matches": stats['antisense_matches'],
                "match_rate": round(
                    (stats['total_matches'] / total_sequences * 100) if total_sequences > 0 else 0.0,
                    2
                )
            }
            for oligo_id, stats in oligo_match_stats.items()
        }
        
        # Sort patterns by count (descending)
        sorted_patterns = sorted(
            alignment_dict.items(),
            key=lambda x: x[1]["count"],
            reverse=True
        )
        
        result["patterns"] = [
            {
                "pattern": pattern,
                "count": data["count"],
                "total_mismatches": data["total_mismatches"],
                "matched_oligos": data["matched_oligos"],
                "examples": data["examples"]
            }
            for pattern, data in sorted_patterns
        ]
        
        return result
    
    except Exception as e:
        result["error"] = f"Unexpected error: {str(e)}"
        return result


# =============================================================================
# Convenience Functions
# =============================================================================

def create_oligos_json(oligos_dict: dict) -> list:
    """
    Helper function to create oligos list from a simple dictionary.
    
    Args:
        oligos_dict: Dictionary mapping oligo IDs to sequences
                    Example: {"FWD": "ATCG", "REV": "GCTA"}
                    
    Returns:
        List in the format expected by run_blast_oligo_analysis
    """
    return [{"id": k, "sequence": v} for k, v in oligos_dict.items()]


# =============================================================================
# Module Test / Example Usage
# =============================================================================

if __name__ == "__main__":
    # Example usage (won't actually run without valid inputs)
    print("BLAST Oligo Analyzer Module")
    print("=" * 40)
    print("\nExample usage:")
    print("""
from blast_oligo_analyzer import run_blast_oligo_analysis

result = run_blast_oligo_analysis(
    email="your.email@example.com",
    tax_id="12345",
    date_from="2020/01/01",
    date_to="2024/12/31",
    reference_sequence="ATCGATCGATCG...",
    oligos=[
        {"id": "FWD_PRIMER", "sequence": "ATCGATCG"},
        {"id": "REV_PRIMER", "sequence": "GCTAGCTA"},
        {"id": "PROBE", "sequence": "NNNNNNNN"}
    ],
    blast_identity=70.0,
    blast_coverage=50.0,
    aligner_mode="local",
    aligner_match_score=2.0,
    aligner_mismatch_score=-1.0,
    aligner_open_gap_score=-2.0,
    aligner_extend_gap_score=-0.5,
    oligo_min_coverage=0.8,
    min_oligos_matched=1
)

if result["success"]:
    print(f"Found {len(result['patterns'])} unique patterns")
    print(f"Alignment rate: {result['statistics']['alignment_rate']}%")
else:
    print(f"Error: {result['error']}")
""")