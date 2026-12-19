"""
Bioinformatics utilities for BioPromoter AI:
- FASTA parsing & strict IUPAC DNA validation
- Nucleotide, dinucleotide, trinucleotide composition & sliding-window GC
- Reverse complement
- Promoter motif scanning (-10, -35, extended -10, AT-rich regions)
- Genuine local sequence alignment via Biopython PairwiseAligner
- Comparative genomics pairwise matrix
"""

from __future__ import annotations

import itertools
import re
from typing import Any, Dict, List, Optional, Tuple
try:
    from Bio.Align import PairwiseAligner
    HAS_BIOPYTHON_ALIGN = True
except ImportError:
    PairwiseAligner = None
    HAS_BIOPYTHON_ALIGN = False

STANDARD_BASES = set("ATGC")
IUPAC_AMBIGUOUS = set("NRYSWKMBDHV")
ALL_VALID_DNA = STANDARD_BASES | IUPAC_AMBIGUOUS

IUPAC_COMPLEMENT = {
    "A": "T", "T": "A", "G": "C", "C": "G",
    "R": "Y", "Y": "R", "S": "S", "W": "W",
    "K": "M", "M": "K", "B": "V", "V": "B",
    "D": "H", "H": "D", "N": "N",
}

ALL_DINUCLEOTIDES = ["".join(p) for p in itertools.product("ATGC", repeat=2)]
ALL_TRINUCLEOTIDES = ["".join(p) for p in itertools.product("ATGC", repeat=3)]


def parse_fasta_or_raw(raw_text: str) -> List[Dict[str, str]]:
    """
    Parse raw DNA text or single/multi-FASTA formatted text.
    Returns list of {"id": str, "description": str, "sequence": str}.
    """
    text = raw_text.strip()
    if not text:
        return []

    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if any(ln.startswith(">") for ln in lines):
        records: List[Dict[str, str]] = []
        current_id: Optional[str] = None
        current_desc = ""
        seq_parts: List[str] = []

        for ln in lines:
            if ln.startswith(">"):
                if current_id is not None:
                    records.append({
                        "id": current_id,
                        "description": current_desc,
                        "sequence": "".join(seq_parts).replace(" ", "").upper(),
                    })
                header = ln[1:].strip()
                parts = header.split(None, 1)
                current_id = parts[0] if parts else f"seq_{len(records) + 1}"
                current_desc = parts[1] if len(parts) > 1 else ""
                seq_parts = []
            else:
                if current_id is None:
                    raise ValueError("FASTA format error: sequence data appeared before any '>' header line.")
                seq_parts.append(ln)

        if current_id is not None:
            records.append({
                "id": current_id,
                "description": current_desc,
                "sequence": "".join(seq_parts).replace(" ", "").upper(),
            })
        return records
    else:
        cleaned = re.sub(r"\s+", "", text).upper()
        return [{"id": "submitted_sequence", "description": "Direct sequence input", "sequence": cleaned}]


def validate_dna_sequence(seq: str) -> Dict[str, Any]:
    """
    Validate a DNA sequence without silently converting ambiguous IUPAC bases.
    """
    if not seq:
        return {
            "is_valid": False,
            "length": 0,
            "invalid_chars": [],
            "ambiguous_bases": {},
            "ambiguous_count": 0,
            "has_ambiguous": False,
            "warnings": ["Empty DNA sequence provided."],
            "errors": ["Sequence is empty."],
        }

    seq_upper = seq.upper()
    invalid_positions: List[Dict[str, Any]] = []
    ambiguous_counts: Dict[str, int] = {}

    for idx, ch in enumerate(seq_upper):
        if ch in STANDARD_BASES:
            continue
        elif ch in IUPAC_AMBIGUOUS:
            ambiguous_counts[ch] = ambiguous_counts.get(ch, 0) + 1
        else:
            invalid_positions.append({"char": ch, "position": idx + 1})

    ambiguous_total = sum(ambiguous_counts.values())
    errors: List[str] = []
    warnings: List[str] = []

    if invalid_positions:
        unique_invalid = sorted(set(item["char"] for item in invalid_positions))
        errors.append(
            f"Invalid non-DNA character(s) found: {', '.join(unique_invalid)} "
            f"({len(invalid_positions)} occurrence(s)). Allowed: A, T, G, C and IUPAC ambiguous codes."
        )

    if ambiguous_total > 0:
        pct = (ambiguous_total / len(seq_upper)) * 100
        warnings.append(
            f"Contains {ambiguous_total} ambiguous IUPAC nucleotide(s) ({pct:.2f}%): "
            + ", ".join(f"{k}={v}" for k, v in sorted(ambiguous_counts.items()))
            + ". Ambiguous bases are preserved transparently and excluded from strict ATGC k-mer counts."
        )

    if len(seq_upper) < 20:
        warnings.append(f"Very short sequence ({len(seq_upper)} bp). Promoter context typically requires >= 57 bp.")
    elif len(seq_upper) < 57:
        warnings.append(
            f"Sequence length ({len(seq_upper)} bp) is shorter than the 57 bp E. coli benchmark window."
        )

    # Check homopolymer runs >= 6
    homopolymers = re.findall(r"(A{6,}|T{6,}|G{6,}|C{6,})", seq_upper)
    if homopolymers:
        warnings.append(
            f"Detected {len(homopolymers)} homopolymer run(s) of >= 6 identical bases "
            f"(longest: {max(len(h) for h in homopolymers)} bp)."
        )

    return {
        "is_valid": len(errors) == 0,
        "length": len(seq_upper),
        "invalid_chars": invalid_positions[:50],
        "ambiguous_bases": ambiguous_counts,
        "ambiguous_count": ambiguous_total,
        "has_ambiguous": ambiguous_total > 0,
        "warnings": warnings,
        "errors": errors,
    }


def reverse_complement(seq: str) -> str:
    return "".join(IUPAC_COMPLEMENT.get(ch, ch) for ch in reversed(seq.upper()))


def analyze_sequence(seq: str, seq_id: str = "submitted_sequence", window_size: int = 15) -> Dict[str, Any]:
    """
    Perform comprehensive sequence composition and quality analysis.
    GC% = ((G + C) / Total nucleotides) * 100
    AT% = ((A + T) / Total nucleotides) * 100
    """
    seq_upper = re.sub(r"\s+", "", seq).upper()
    validation = validate_dna_sequence(seq_upper)
    if not validation["is_valid"]:
        return {
            "id": seq_id,
            "sequence": seq_upper,
            "validation": validation,
        }

    total = len(seq_upper)
    counts = {b: seq_upper.count(b) for b in ["A", "T", "G", "C"]}
    ambiguous_count = validation["ambiguous_count"]

    gc_percent = ((counts["G"] + counts["C"]) / total) * 100.0 if total > 0 else 0.0
    at_percent = ((counts["A"] + counts["T"]) / total) * 100.0 if total > 0 else 0.0

    warnings = list(validation["warnings"])
    if gc_percent < 25.0:
        warnings.append(f"Unusually low GC content ({gc_percent:.2f}%).")
    elif gc_percent > 75.0:
        warnings.append(f"Unusually high GC content ({gc_percent:.2f}%).")
    validation["warnings"] = warnings

    # Dinucleotides (strictly ATGC pairs)
    di_counts = {di: 0 for di in ALL_DINUCLEOTIDES}
    valid_di_total = 0
    for i in range(total - 1):
        di = seq_upper[i : i + 2]
        if di in di_counts:
            di_counts[di] += 1
            valid_di_total += 1
    di_freqs = {
        di: round((c / valid_di_total) * 100.0, 3) if valid_di_total > 0 else 0.0
        for di, c in di_counts.items()
    }

    # Trinucleotides (strictly ATGC triplets)
    tri_counts = {tri: 0 for tri in ALL_TRINUCLEOTIDES}
    valid_tri_total = 0
    for i in range(total - 2):
        tri = seq_upper[i : i + 3]
        if tri in tri_counts:
            tri_counts[tri] += 1
            valid_tri_total += 1
    tri_freqs = {
        tri: round((c / valid_tri_total) * 100.0, 3) if valid_tri_total > 0 else 0.0
        for tri, c in tri_counts.items()
    }
    top_trinucleotides = sorted(
        [{"kmer": k, "count": tri_counts[k], "frequency_pct": v} for k, v in tri_freqs.items() if tri_counts[k] > 0],
        key=lambda x: (-x["count"], x["kmer"]),
    )[:15]

    # Sliding-window GC distribution
    eff_window = min(window_size, max(5, total // 4)) if total >= 10 else total
    eff_window = max(1, eff_window)
    step = 1 if total <= 120 else max(1, total // 60)
    gc_distribution: List[Dict[str, Any]] = []
    for start in range(0, max(1, total - eff_window + 1), step):
        sub = seq_upper[start : start + eff_window]
        sub_gc = ((sub.count("G") + sub.count("C")) / len(sub)) * 100.0
        sub_at = ((sub.count("A") + sub.count("T")) / len(sub)) * 100.0
        gc_distribution.append({
            "position": start + 1,
            "end": start + len(sub),
            "gc_percent": round(sub_gc, 2),
            "at_percent": round(sub_at, 2),
        })

    return {
        "id": seq_id,
        "sequence": seq_upper,
        "reverse_complement": reverse_complement(seq_upper),
        "length": total,
        "gc_percent": round(gc_percent, 2),
        "at_percent": round(at_percent, 2),
        "nucleotide_counts": {
            "A": counts["A"],
            "T": counts["T"],
            "G": counts["G"],
            "C": counts["C"],
            "Ambiguous": ambiguous_count,
        },
        "nucleotide_percentages": {
            "A": round((counts["A"] / total) * 100.0, 2),
            "T": round((counts["T"] / total) * 100.0, 2),
            "G": round((counts["G"] / total) * 100.0, 2),
            "C": round((counts["C"] / total) * 100.0, 2),
            "Ambiguous": round((ambiguous_count / total) * 100.0, 2),
        },
        "dinucleotide_frequencies": di_freqs,
        "dinucleotide_counts": di_counts,
        "trinucleotide_frequencies": tri_freqs,
        "top_trinucleotides": top_trinucleotides,
        "gc_distribution": gc_distribution,
        "gc_window_size": eff_window,
        "validation": validation,
    }


PROMOTER_MOTIFS = [
    {
        "name": "-10 Box (Pribnow Box)",
        "consensus": "TATAAT",
        "sigma_factor": "Sigma-70 (E. coli) / Sigma-A (B. subtilis)",
        "biological_role": "Primary AT-rich core promoter element (~10 bp upstream of TSS) where RNA polymerase initiates DNA strand melting.",
    },
    {
        "name": "-35 Box",
        "consensus": "TTGACA",
        "sigma_factor": "Sigma-70 (E. coli) / Sigma-A (B. subtilis)",
        "biological_role": "Upstream recognition element (~35 bp upstream of TSS) bound by domain 4 of the sigma subunit.",
    },
    {
        "name": "Extended -10 Element",
        "consensus": "TGNTATAAT",
        "sigma_factor": "Sigma-70 (extended -10 class)",
        "biological_role": "TG dinucleotide 1 bp upstream of -10 box can compensate for weak or absent -35 elements.",
    },
    {
        "name": "AT-rich UP-like Tract",
        "consensus": "AAAAAT",
        "sigma_factor": "RNAP alpha-CTD (UP element motif)",
        "biological_role": "AT-rich upstream tract that can enhance transcription via RNA polymerase alpha-subunit C-terminal domain interaction.",
    },
]


def _hamming_with_iupac(sub: str, consensus: str) -> Tuple[int, List[Dict[str, Any]]]:
    mismatches = 0
    details: List[Dict[str, Any]] = []
    for idx, (s_ch, c_ch) in enumerate(zip(sub, consensus)):
        if c_ch == "N":
            if s_ch not in ALL_VALID_DNA:
                mismatches += 1
                details.append({"offset": idx, "expected": c_ch, "observed": s_ch})
        elif s_ch != c_ch:
            mismatches += 1
            details.append({"offset": idx, "expected": c_ch, "observed": s_ch})
    return mismatches, details


def scan_promoter_motifs(
    seq: str,
    max_mismatches: int = 1,
    organism: str = "Escherichia coli K-12",
) -> Dict[str, Any]:
    """
    Scan a DNA sequence for approximate matches to bacterial promoter consensus motifs.
    """
    seq_upper = re.sub(r"\s+", "", seq).upper()
    validation = validate_dna_sequence(seq_upper)
    if not validation["is_valid"]:
        return {"error": "; ".join(validation["errors"]), "hits": []}

    hits: List[Dict[str, Any]] = []
    for motif in PROMOTER_MOTIFS:
        cons = motif["consensus"]
        mlen = len(cons)
        if len(seq_upper) < mlen:
            continue
        allowed = min(max_mismatches, mlen - 2)
        for i in range(len(seq_upper) - mlen + 1):
            sub = seq_upper[i : i + mlen]
            mm, mm_details = _hamming_with_iupac(sub, cons)
            if mm <= allowed:
                identity_pct = ((mlen - mm) / mlen) * 100.0
                hits.append({
                    "motif_name": motif["name"],
                    "consensus": cons,
                    "matched_sequence": sub,
                    "start": i + 1,
                    "end": i + mlen,
                    "mismatches": mm,
                    "mismatch_details": mm_details,
                    "identity_percent": round(identity_pct, 1),
                    "sigma_factor": motif["sigma_factor"],
                    "biological_role": motif["biological_role"],
                })

    # Detect -35 / -10 pairs with plausible spacer (14-21 bp, optimal 16-18 bp)
    box35_hits = [h for h in hits if h["motif_name"] == "-35 Box"]
    box10_hits = [h for h in hits if h["motif_name"] == "-10 Box (Pribnow Box)"]
    spacer_pairs: List[Dict[str, Any]] = []
    for b35 in box35_hits:
        for b10 in box10_hits:
            spacer = b10["start"] - b35["end"] - 1
            if 13 <= spacer <= 22:
                spacer_pairs.append({
                    "box35_start": b35["start"],
                    "box35_seq": b35["matched_sequence"],
                    "box10_start": b10["start"],
                    "box10_seq": b10["matched_sequence"],
                    "spacer_length": spacer,
                    "is_optimal_spacer": 15 <= spacer <= 19,
                    "combined_mismatches": b35["mismatches"] + b10["mismatches"],
                })

    # AT-rich windows (12 bp windows with AT% >= 70%)
    at_rich_regions: List[Dict[str, Any]] = []
    w = min(12, len(seq_upper))
    if w >= 6:
        for i in range(len(seq_upper) - w + 1):
            sub = seq_upper[i : i + w]
            at_pct = ((sub.count("A") + sub.count("T")) / w) * 100.0
            if at_pct >= 70.0:
                at_rich_regions.append({
                    "start": i + 1,
                    "end": i + w,
                    "at_percent": round(at_pct, 1),
                    "sequence": sub,
                })

    organism_note = (
        "E. coli sigma-70 consensus motifs (TTGACA at -35 and TATAAT at -10 with 15-19 bp spacer) "
        "are well-characterized, though individual promoters frequently deviate at 1-3 positions."
        if "coli" in organism.lower()
        else f"Selected organism ({organism}) may use distinct sigma factors or alternative promoter architectures; "
             "E. coli sigma-70 consensus patterns are shown as a comparative reference only."
    )

    return {
        "sequence_length": len(seq_upper),
        "organism_context": organism,
        "organism_note": organism_note,
        "max_mismatches": max_mismatches,
        "hits": sorted(hits, key=lambda x: (x["start"], x["mismatches"])),
        "spacer_pairs": sorted(spacer_pairs, key=lambda x: x["combined_mismatches"]),
        "at_rich_regions": at_rich_regions[:20],
        "disclaimer": (
            "Computational motif scanning identifies approximate sequence matches to known consensus patterns. "
            "Motif presence alone does NOT confirm promoter activity or RNA polymerase binding in vivo."
        ),
    }


def _smith_waterman_local(q: str, s: str) -> Dict[str, Any]:
    """
    Genuine Smith-Waterman local alignment (match=+2, mismatch=-1, linear gap=-2).
    Used when Biopython's C-extension PairwiseAligner is unavailable.
    """
    m, n = len(q), len(s)
    match_score = 2.0
    mismatch_score = -1.0
    gap_penalty = -2.0

    # H[i][j] = score, trace[i][j] = 0:stop, 1:diag, 2:up(del in q / gap in q), 3:left(gap in s)
    H = [[0.0] * (n + 1) for _ in range(m + 1)]
    trace = [[0] * (n + 1) for _ in range(m + 1)]

    max_score = 0.0
    max_pos = (0, 0)

    for i in range(1, m + 1):
        qi = q[i - 1]
        for j in range(1, n + 1):
            diag = H[i - 1][j - 1] + (match_score if qi == s[j - 1] else mismatch_score)
            up = H[i - 1][j] + gap_penalty
            left = H[i][j - 1] + gap_penalty
            best = max(0.0, diag, up, left)
            H[i][j] = best
            if best == 0.0:
                trace[i][j] = 0
            elif best == diag:
                trace[i][j] = 1
            elif best == up:
                trace[i][j] = 2
            else:
                trace[i][j] = 3
            if best > max_score:
                max_score = best
                max_pos = (i, j)

    if max_score <= 0.0:
        return {
            "score": 0.0, "alignment_length": 0, "matches": 0, "mismatches": 0,
            "insertions": 0, "deletions": 0, "identity_percent": 0.0, "query_coverage_percent": 0.0,
            "query_aligned": "", "match_line": "", "subject_aligned": "",
            "query_start": 0, "query_end": 0, "subject_start": 0, "subject_end": 0,
        }

    i, j = max_pos
    q_end, s_end = i, j
    q_aln, s_aln, m_line = [], [], []
    matches = mismatches = insertions = deletions = 0

    while i > 0 and j > 0 and trace[i][j] != 0:
        t = trace[i][j]
        if t == 1:
            qc, sc = q[i - 1], s[j - 1]
            q_aln.append(qc)
            s_aln.append(sc)
            if qc == sc:
                m_line.append("|")
                matches += 1
            else:
                m_line.append(".")
                mismatches += 1
            i -= 1
            j -= 1
        elif t == 2:
            q_aln.append(q[i - 1])
            s_aln.append("-")
            m_line.append(" ")
            insertions += 1
            i -= 1
        else:
            q_aln.append("-")
            s_aln.append(s[j - 1])
            m_line.append(" ")
            deletions += 1
            j -= 1

    q_aligned = "".join(reversed(q_aln))
    s_aligned = "".join(reversed(s_aln))
    match_line = "".join(reversed(m_line))
    aln_len = len(q_aligned)
    aligned_q_residues = matches + mismatches + insertions

    return {
        "score": round(float(max_score), 2),
        "alignment_length": aln_len,
        "matches": int(matches),
        "mismatches": int(mismatches),
        "insertions": int(insertions),
        "deletions": int(deletions),
        "identity_percent": round((matches / aln_len) * 100.0, 2) if aln_len > 0 else 0.0,
        "query_coverage_percent": round(min(100.0, (aligned_q_residues / len(q)) * 100.0), 2),
        "query_aligned": q_aligned,
        "match_line": match_line,
        "subject_aligned": s_aligned,
        "query_start": i + 1,
        "query_end": q_end,
        "subject_start": j + 1,
        "subject_end": s_end,
    }


def local_sequence_alignment(query: str, subject: str) -> Dict[str, Any]:
    """
    Perform genuine Smith-Waterman local sequence alignment using Biopython PairwiseAligner
    (or pure-Python Smith-Waterman fallback if C-extension is unavailable).
    """
    q = re.sub(r"\s+", "", query).upper()
    s = re.sub(r"\s+", "", subject).upper()

    if not q or not s:
        raise ValueError("Both query and subject sequences must be non-empty for alignment.")

    if not HAS_BIOPYTHON_ALIGN or PairwiseAligner is None:
        return _smith_waterman_local(q, s)

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5

    alignments = aligner.align(q, s)
    if len(alignments) == 0:
        return {
            "score": 0.0,
            "alignment_length": 0,
            "matches": 0,
            "mismatches": 0,
            "insertions": 0,
            "deletions": 0,
            "identity_percent": 0.0,
            "query_coverage_percent": 0.0,
            "query_aligned": "",
            "match_line": "",
            "subject_aligned": "",
            "query_start": 0,
            "query_end": 0,
            "subject_start": 0,
            "subject_end": 0,
        }

    best = alignments[0]
    q_blocks, s_blocks = best.aligned

    if len(q_blocks) == 0:
        return {
            "score": float(best.score),
            "alignment_length": 0,
            "matches": 0,
            "mismatches": 0,
            "insertions": 0,
            "deletions": 0,
            "identity_percent": 0.0,
            "query_coverage_percent": 0.0,
            "query_aligned": "",
            "match_line": "",
            "subject_aligned": "",
            "query_start": 0,
            "query_end": 0,
            "subject_start": 0,
            "subject_end": 0,
        }

    q_aligned_parts: List[str] = []
    s_aligned_parts: List[str] = []
    match_parts: List[str] = []

    matches = 0
    mismatches = 0
    insertions = 0  # gaps in subject (extra bases in query)
    deletions = 0   # gaps in query (extra bases in subject)

    # PairwiseAligner returns NumPy integer coordinates. Convert them before
    # arithmetic so gap counts and response fields remain JSON-serializable.
    prev_q_end = int(q_blocks[0][0])
    prev_s_end = int(s_blocks[0][0])

    for (q_start, q_end), (s_start, s_end) in zip(q_blocks, s_blocks):
        q_start, q_end, s_start, s_end = map(int, (q_start, q_end, s_start, s_end))
        # Gap between blocks
        q_gap = q_start - prev_q_end
        s_gap = s_start - prev_s_end
        if q_gap > 0:
            seg = q[prev_q_end:q_start]
            q_aligned_parts.append(seg)
            s_aligned_parts.append("-" * q_gap)
            match_parts.append(" " * q_gap)
            insertions += q_gap
        if s_gap > 0:
            seg = s[prev_s_end:s_start]
            q_aligned_parts.append("-" * s_gap)
            s_aligned_parts.append(seg)
            match_parts.append(" " * s_gap)
            deletions += s_gap

        # Aligned block
        q_seg = q[q_start:q_end]
        s_seg = s[s_start:s_end]
        q_aligned_parts.append(q_seg)
        s_aligned_parts.append(s_seg)
        for qc, sc in zip(q_seg, s_seg):
            if qc == sc:
                match_parts.append("|")
                matches += 1
            else:
                match_parts.append(".")
                mismatches += 1

        prev_q_end = q_end
        prev_s_end = s_end

    q_aligned = "".join(q_aligned_parts)
    s_aligned = "".join(s_aligned_parts)
    match_line = "".join(match_parts)
    aln_len = len(q_aligned)

    q_span_start = int(q_blocks[0][0]) + 1
    q_span_end = int(q_blocks[-1][1])
    s_span_start = int(s_blocks[0][0]) + 1
    s_span_end = int(s_blocks[-1][1])

    aligned_query_bases = q_span_end - q_span_start + 1 - deletions
    # Actually aligned query bases = matches + mismatches + insertions
    aligned_q_residues = matches + mismatches + insertions
    identity_pct = (matches / aln_len) * 100.0 if aln_len > 0 else 0.0
    coverage_pct = (aligned_q_residues / len(q)) * 100.0 if len(q) > 0 else 0.0

    return {
        "score": round(float(best.score), 2),
        "alignment_length": aln_len,
        "matches": matches,
        "mismatches": mismatches,
        "insertions": insertions,
        "deletions": deletions,
        "identity_percent": round(identity_pct, 2),
        "query_coverage_percent": round(min(100.0, coverage_pct), 2),
        "query_aligned": q_aligned,
        "match_line": match_line,
        "subject_aligned": s_aligned,
        "query_start": q_span_start,
        "query_end": q_span_end,
        "subject_start": s_span_start,
        "subject_end": s_span_end,
    }


def compare_multiple_sequences(records: List[Dict[str, str]]) -> Dict[str, Any]:
    """
    Compare multiple DNA sequences (pairwise local alignment identity matrix, GC%, composition, motifs).
    """
    if len(records) < 2:
        raise ValueError("At least 2 sequences are required for comparative genomics analysis.")

    analyses = []
    motif_summaries = []
    for rec in records:
        seq_id = rec["id"]
        seq = rec["sequence"]
        a = analyze_sequence(seq, seq_id=seq_id)
        if not a["validation"]["is_valid"]:
            raise ValueError(f"Sequence '{seq_id}' is invalid: {'; '.join(a['validation']['errors'])}")
        analyses.append(a)
        m = scan_promoter_motifs(seq, max_mismatches=1)
        motif_summaries.append({
            "id": seq_id,
            "total_motif_hits": len(m["hits"]),
            "box10_hits": sum(1 for h in m["hits"] if h["motif_name"] == "-10 Box (Pribnow Box)"),
            "box35_hits": sum(1 for h in m["hits"] if h["motif_name"] == "-35 Box"),
            "spacer_pairs": len(m["spacer_pairs"]),
        })

    n = len(records)
    identity_matrix: List[List[float]] = [[0.0] * n for _ in range(n)]
    pairwise_alignments: List[Dict[str, Any]] = []

    for i in range(n):
        identity_matrix[i][i] = 100.0
        for j in range(i + 1, n):
            aln = local_sequence_alignment(records[i]["sequence"], records[j]["sequence"])
            identity_matrix[i][j] = aln["identity_percent"]
            identity_matrix[j][i] = aln["identity_percent"]
            pairwise_alignments.append({
                "seq_a": records[i]["id"],
                "seq_b": records[j]["id"],
                "alignment": aln,
            })

    return {
        "sequence_ids": [r["id"] for r in records],
        "analyses": analyses,
        "motif_summaries": motif_summaries,
        "identity_matrix": identity_matrix,
        "pairwise_alignments": pairwise_alignments,
        "scientific_note": (
            "Sequence similarity and conserved GC/motif patterns do NOT establish conserved promoter function "
            "across organisms. Experimental validation (e.g., RNA-seq TSS mapping or reporter assays) is required."
        ),
    }
