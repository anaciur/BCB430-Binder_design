#!/usr/bin/env python3
"""
Offline SLiM scanner for SHANK3 (or any protein).

- Reads a FASTA file (1 sequence)
- Optionally restricts to IDRs (from your IDR TSV)
- Optionally adds IUPRED + ANCHOR averages (from raw IUPRED file)
- Scans for simple SLiM patterns using regex
- Saves results as TSV

You can extend SLIM_LIBRARY with more motifs over time.
"""

import re
import os
import pandas as pd

from protein_IDR_pipeline import parse_iupred_file


# ----------------- SLiM library (can be extended) -----------------

SLIM_LIBRARY = [
    {
        "name": "LIG_WW_PPXY",
        "pattern": r"PP.Y",
        "description": "Canonical PPxY motif (WW domain binding)"
    },
    {
        "name": "LIG_SH3_PxxP",
        "pattern": r"P..P",
        "description": "Generic PxxP SH3-binding motif"
    },
    {
        "name": "LIG_PDZ_Cterm_x[ST]V",
        "pattern": r".[ST]V$",  # only C-terminal; handled specially
        "description": "Simplified PDZ-binding C-terminal motif"
    },
    {
        "name": "LIG_14-3-3_pSXP",
        "pattern": r"[RST].{0,2}pS.{0,2}P",  # placeholder, requires phospho info (conceptual)
        "description": "Example 14-3-3-like motif (conceptual)"
    },
    # Add more motifs as needed...
]


# ----------------- Helpers -----------------

def read_fasta_sequence(fasta_path: str) -> str:
    """Read the first sequence from a FASTA file and return as a single string."""
    seq_lines = []
    with open(fasta_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                continue
            seq_lines.append(line)
    seq = "".join(seq_lines)
    if not seq:
        raise ValueError(f"No sequence found in FASTA: {fasta_path}")
    return seq


def load_idrs(idr_file: str):
    """
    Load IDR table from your Q9BYB0_IDRs.tsv (or similar).
    Assumes columns: IDR, Start, End, Length, Average_IUPRED
    """
    idrs = pd.read_csv(idr_file, sep="\t", comment="#")
    ranges = []
    for _, row in idrs.iterrows():
        ranges.append((int(row["Start"]), int(row["End"])))
    return ranges


def pos_in_any_idr(pos_start: int, pos_end: int, idr_ranges):
    """Return True if [pos_start, pos_end] lies fully within any IDR range."""
    for (s, e) in idr_ranges:
        if pos_start >= s and pos_end <= e:
            return True
    return False


def load_scores_from_iupred(iupred_raw_file: str):
    """
    Use existing parse_iupred_file() to load:

    residues = [
        {"pos": int, "aa": str, "iupred": float, "anchor": float}, ...
    ]

    Returns dicts indexed by position.
    """
    residues = parse_iupred_file(iupred_raw_file)
    iup = {r["pos"]: r["iupred"] for r in residues}
    anc = {r["pos"]: r["anchor"] for r in residues}
    return iup, anc


def compute_mean_scores(start: int, end: int, iup_dict, anc_dict):
    """Compute mean IUPRED and ANCHOR in [start, end]."""
    i_vals, a_vals = [], []
    for pos in range(start, end + 1):
        if pos in iup_dict:
            i_vals.append(iup_dict[pos])
            a_vals.append(anc_dict[pos])
    if not i_vals:
        return None, None
    mean_i = sum(i_vals) / len(i_vals)
    mean_a = sum(a_vals) / len(a_vals)
    return mean_i, mean_a


# ----------------- Core SLiM scanner -----------------

def scan_slms(
    fasta_file: str,
    idr_file: str = None,
    iupred_raw_file: str = None,
    output_file: str = "slims.tsv"
):
    """
    Scan a protein sequence for SLiMs using SLIM_LIBRARY.

    Args:
        fasta_file: path to FASTA (e.g. results/Q9BYB0/Q9BYB0.fasta)
        idr_file:   optional path to IDR TSV to restrict motifs to IDRs
        iupred_raw_file: optional path to raw IUPRED file for mean IUPRED/ANCHOR
        output_file: path to output TSV

    Returns:
        pandas.DataFrame with SLiM hits.
    """
    seq = read_fasta_sequence(fasta_file)
    seq_len = len(seq)

    idr_ranges = []
    if idr_file is not None:
        idr_ranges = load_idrs(idr_file)

    iup_dict, anc_dict = {}, {}
    if iupred_raw_file is not None:
        iup_dict, anc_dict = load_scores_from_iupred(iupred_raw_file)

    rows = []

    for motif in SLIM_LIBRARY:
        name = motif["name"]
        pattern = motif["pattern"]
        desc = motif["description"]

        # Most motifs are internal; PDZ-like "C-term" ones need special handling.
        # We will handle C-terminal ones by checking the end position.
        is_cterm = pattern.endswith("$")

        # Compile regex; by default, no special flags
        regex = re.compile(pattern)

        if is_cterm:
            # For C-terminal motifs, apply the pattern to the whole sequence as-is.
            matches = list(regex.finditer(seq))
        else:
            matches = list(regex.finditer(seq))

        for m in matches:
            start = m.start() + 1  # 1-based
            end = m.end()          # already 1-based end
            matched_seq = m.group(0)

            # Optionally restrict to IDRs
            inside_idr = True
            if idr_ranges:
                inside_idr = pos_in_any_idr(start, end, idr_ranges)
            if not inside_idr:
                continue

            # Optionally get mean IUPRED/ANCHOR
            mean_i, mean_a = None, None
            score = None
            if iup_dict:
                mean_i, mean_a = compute_mean_scores(start, end, iup_dict, anc_dict)
                if mean_i is not None and mean_a is not None:
                    # Simple combined score (tweak weights if you want)
                    score = 0.6 * mean_a + 0.4 * mean_i

            rows.append(
                {
                    "Motif_Name": name,
                    "Description": desc,
                    "Pattern": pattern,
                    "Start": start,
                    "End": end,
                    "Length": end - start + 1,
                    "Sequence": matched_seq,
                    "Inside_IDR": inside_idr,
                    "Mean_IUPRED": mean_i,
                    "Mean_ANCHOR": mean_a,
                    "Score": score,
                }
            )

    df = pd.DataFrame(rows)
    if not df.empty:
        # Sort by score if available, else by Start
        if "Score" in df.columns:
            df.sort_values(["Score", "Start"], ascending=[False, True], inplace=True)
        else:
            df.sort_values("Start", inplace=True)

    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    df.to_csv(output_file, sep="\t", index=False)
    print(f"✅ SLiM scan finished. Results: {output_file}")
    return df


if __name__ == "__main__":
    # Simple interactive usage
    fasta = input("FASTA file path (e.g. results/Q9BYB0/Q9BYB0.fasta): ").strip()
    idr = input("IDR TSV path (or empty to skip): ").strip() or None
    iup = input("Raw IUPRED file path (or empty to skip): ").strip() or None

    out = "slims_in_idrs.tsv"
    scan_slms(fasta, idr_file=idr, iupred_raw_file=iup, output_file=out)
    print("🎉 Done.")
