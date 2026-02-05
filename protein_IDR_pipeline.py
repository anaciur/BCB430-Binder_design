#!/usr/bin/env python3
"""
Small pipeline:

1. Given a UniProt ID or name (e.g. "Q9BYB0" or "SHANK3"),
   download the canonical FASTA from UniProt.
2. You paste that FASTA into the IUPred2A webserver and download the raw table.
3. Script parses the IUPred table, finds IDRs (score > 0.5),
   and saves a summary table with:
      IDR, Start, End, Length, Average_IUPRED
"""

import os
import re
import requests
from datetime import datetime

from prosite_scan import run_scanprosite_and_save

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb"


# ---------- UniProt helpers ----------

def looks_like_accession(q: str) -> bool:
    """
    Rough check if the query looks like a UniProt accession.
    Examples: Q9BYB0, P12345
    """
    q = q.strip()
    return bool(re.fullmatch(r"[A-NR-Z][0-9][A-Z0-9]{3}[0-9]", q))


def fetch_uniprot_fasta(query: str, out_root: str = "results"):
    """
    Fetch canonical sequence from UniProt (FASTA) and save to disk.

    Returns:
        accession, entry_name, length, fasta_path, folder
    """
    os.makedirs(out_root, exist_ok=True)

    if looks_like_accession(query):
        # Direct accession fetch
        url = f"{UNIPROT_ENTRY_URL}/{query}.fasta"
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        fasta = r.text
    else:
        # Generic search: use whatever the user typed as query
        params = {
            "query": query,
            "format": "fasta",
            "size": "1"  # first hit only
        }
        r = requests.get(UNIPROT_SEARCH_URL, params=params, timeout=60)
        r.raise_for_status()
        fasta = r.text

    lines = [ln for ln in fasta.splitlines() if ln.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError("Could not get a valid FASTA from UniProt.")

    header = lines[0]
    seq = "".join(lines[1:]).strip()

    # UniProt FASTA header is like:
    # >sp|Q9BYB0|SHAN3_HUMAN SH3 and multiple ankyrin repeat domains protein 3 OS=Homo sapiens ...
    parts = header.split()
    acc = None
    entry_name = None
    if "|" in parts[0]:
        hparts = parts[0].split("|")
        if len(hparts) >= 3:
            acc = hparts[1]
            entry_name = hparts[2]
    if acc is None:
        # Fallback: take first word after '>'
        acc = parts[0].lstrip(">")
        entry_name = acc

    length = len(seq)

    # Folder for this protein
    folder = os.path.join(out_root, acc)
    os.makedirs(folder, exist_ok=True)

    fasta_path = os.path.join(folder, f"{acc}.fasta")
    with open(fasta_path, "w") as f:
        f.write(fasta)

    # Also log a little info file
    info_path = os.path.join(folder, "meta.txt")
    with open(info_path, "w") as f:
        f.write(f"Accession: {acc}\n")
        f.write(f"Entry name: {entry_name}\n")
        f.write(f"Input query: {query}\n")
        f.write(f"Length: {length}\n")
        f.write(f"Downloaded: {datetime.now().isoformat()}\n")

    print(f"✅ UniProt: {acc} ({entry_name}), length {length} aa")
    print(f"   FASTA saved to: {fasta_path}")

    return acc, entry_name, length, fasta_path, folder


# ---------- IUPred / IDR parsing ----------

def parse_iupred_file(iupred_path: str):
    """
    Parse an IUPred2A raw output file like:

    # POS  AMINO ACID  IUPRED SCORE  ANCHOR SCORE
    1  M  0.5707  0.9946
    2  Q  0.5577  0.9944
    ...

    Returns list of dicts:
      {"pos": int, "aa": str, "iupred": float, "anchor": float}
    """
    residues = []
    with open(iupred_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            pos = int(parts[0])
            aa = parts[1]
            iup = float(parts[2])
            anc = float(parts[3])
            residues.append({"pos": pos, "aa": aa, "iupred": iup, "anchor": anc})
    if not residues:
        raise ValueError(f"No residues parsed from {iupred_path}")
    return residues


def find_idrs(residues, threshold: float = 0.5, min_len: int = 10):
    """
    Find contiguous IDRs where IUPred score > threshold.

    Returns list of dicts:
      {
        "idr_id": int,
        "start": int,
        "end": int,
        "length": int,
        "avg_iupred": float
      }
    """
    idrs = []
    current = []

    for r in residues:
        if r["iupred"] > threshold:
            current.append(r)
        else:
            if current:
                if len(current) >= min_len:
                    idrs.append(current)
                current = []
    # tail
    if current and len(current) >= min_len:
        idrs.append(current)

    result = []
    for i, block in enumerate(idrs, start=1):
        start = block[0]["pos"]
        end = block[-1]["pos"]
        length = end - start + 1
        avg = sum(r["iupred"] for r in block) / len(block)
        result.append(
            {
                "idr_id": i,
                "start": start,
                "end": end,
                "length": length,
                "avg_iupred": avg,
            }
        )
    return result


def save_idr_table(idrs, out_path: str, acc: str, name: str, length: int):
    """
    Save IDR summary as a TSV with header:

    # UniProt: Q9BYB0  Name: SHAN3_HUMAN  Length: 1730
    IDR    Start    End    Length    Average_IUPRED
    """
    with open(out_path, "w") as f:
        #f.write(f"# UniProt: {acc}\tName: {name}\tLength: {length}\n")
        f.write("IDR\tStart\tEnd\tLength\tAverage_IUPRED\n")
        for row in idrs:
            f.write(
                f"{row['idr_id']}\t{row['start']}\t{row['end']}\t"
                f"{row['length']}\t{row['avg_iupred']:.4f}\n"
            )


def extract_idrs(iupred_file: str, acc: str, name: str, length: int, out_folder: str):
    """
    High-level wrapper:
      - parse IUPred file
      - find IDRs
      - save IDR summary table

    Returns path to the TSV.
    """
    residues = parse_iupred_file(iupred_file)
    idrs = find_idrs(residues, threshold=0.5, min_len=10)

    if not idrs:
        print("⚠️ No IDRs found with IUPRED > 0.5 and length ≥ 10.")
    else:
        print(f"✅ Found {len(idrs)} IDRs.")

    out_path = os.path.join(out_folder, f"{acc}_IDRs.tsv")
    save_idr_table(idrs, out_path, acc, name, length)
    print(f"📄 IDR table saved to: {out_path}")
    return out_path


# ---------- Command-line flow ----------

if __name__ == "__main__":
    protein = input(
        "Enter a UniProt ID or name (e.g. Q9BYB0 or SHANK3): "
    ).strip()

    acc, name, length, fasta_path, folder = fetch_uniprot_fasta(protein)

    # --- NEW: run PROSITE automatically (saves XML in the same folder) ---
    with open(fasta_path, "r") as f:
        seq = "".join(line.strip() for line in f if not line.startswith(">"))

    prosite_xml_path = run_scanprosite_and_save(
        seq=seq,
        out_dir=folder,
        basename=acc
    )
    print(f"📄 PROSITE results saved to: {prosite_xml_path}")

    # --- Existing IUPred manual steps ---
    print("\nNow do IUPred2A manually:")
    print("  1. Open: https://iupred2a.elte.hu/plot_new")
    print(f"  2. Paste the FASTA from: {fasta_path}")
    print("  3. Run IUPred (long disorder).")
    print("  4. Download the raw result (the text table with POS, AMINO ACID, etc.)")
    print("  5. Save that file somewhere (e.g. inside this protein's folder).")

    iupred_path = input(
        "\nWhen done, enter the path to the IUPred raw file: "
    ).strip()

    if not os.path.isfile(iupred_path):
        raise FileNotFoundError(f"IUPred file not found: {iupred_path}")

    extract_idrs(iupred_path, acc, name, length, folder)
    print(f"\n🎉 Done. All outputs are under: {folder}")
