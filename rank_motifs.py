import math
import pandas as pd
from protein_IDR_pipeline import parse_iupred_file

def rank_motifs(elm_file, iupred_raw_file, idr_file, output_file):
    # 1. Load IUPRED + ANCHOR per residue
    residues = parse_iupred_file(iupred_raw_file)
    iupred = {r["pos"]: r["iupred"] for r in residues}
    anchor = {r["pos"]: r["anchor"] for r in residues}

    # 2. Load IDRs
    idrs = pd.read_csv(idr_file, sep="\t", comment="#")

    def in_any_idr(start, end):
        for _, idr in idrs.iterrows():
            if start >= idr["Start"] and end <= idr["End"]:
                return True
        return False

    # 3. Load ELM table (adjust sep if needed)
    elm = pd.read_csv(elm_file, sep="\t")

    rows = []
    for _, m in elm.iterrows():
        pos_str = str(m.get("Positions", ""))
        if "-" not in pos_str:
            continue
        try:
            start, end = map(int, pos_str.split("-"))
        except ValueError:
            continue

        length = end - start + 1

        # Collect scores over motif span
        i_vals = []
        a_vals = []
        for p in range(start, end + 1):
            if p in iupred:
                i_vals.append(iupred[p])
                a_vals.append(anchor[p])

        if not i_vals:
            continue

        mean_iupred = sum(i_vals) / len(i_vals)
        mean_anchor = sum(a_vals) / len(a_vals)

        inside_idr = in_any_idr(start, end)

        # Simple combined score (you can tweak weights)
        score = 0.6 * mean_anchor + 0.4 * mean_iupred

        rows.append({
            "ELM_instance": m.get("Instance", ""),
            "ELM_type": m.get("ELMType", ""),
            "Positions": pos_str,
            "Start": start,
            "End": end,
            "Length": length,
            "Inside_IDR": inside_idr,
            "Mean_IUPRED": mean_iupred,
            "Mean_ANCHOR": mean_anchor,
            "Score": score,
        })

    df = pd.DataFrame(rows)

    # Keep only motifs inside IDRs
    df = df[df["Inside_IDR"]].copy()

    # Sort by Score (descending)
    df.sort_values("Score", ascending=False, inplace=True)

    df.to_csv(output_file, sep="\t", index=False)
    print(f"✅ Ranked motifs saved to: {output_file}")
    return df
