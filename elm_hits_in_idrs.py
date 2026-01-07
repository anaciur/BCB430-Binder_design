import re
import pandas as pd

# -------- paths (edit as needed) --------
ELM_TSV = "elm-results.tsv"      # your cleaned ELM table
IDR_TSV = "idr-table.tsv"        # create this from your IDR table (see format below)
OUT_TSV = "elm_hits_in_idrs.tsv"

# -------- load tables --------
elm = pd.read_csv(ELM_TSV, sep="\t", dtype=str).fillna("")
idr = pd.read_csv(IDR_TSV, sep="\t")

# normalize IDR numeric columns
idr["Start"] = pd.to_numeric(idr["Start"])
idr["End"] = pd.to_numeric(idr["End"])

# -------- helpers --------
pos_re = re.compile(r"(\d+)\s*-\s*(\d+)")  # finds 38-42 etc.

def parse_intervals(positions_cell: str):
    """
    From: '38-42 [A]121-125 [A] ...'
    To:  [(38,42), (121,125), ...]
    """
    return [(int(a), int(b)) for a, b in pos_re.findall(positions_cell or "")]

def split_instances(instances_cell: str):
    """
    From: 'SAADG,SLQDA,...'
    To:   ['SAADG','SLQDA',...]
    """
    s = (instances_cell or "").strip()
    if not s:
        return []
    return [x.strip() for x in s.split(",") if x.strip()]

def find_idr_containing_interval(start: int, end: int, idr_df: pd.DataFrame):
    """
    Return the IDR row (as a dict) that fully contains [start,end], else None.
    """
    hit = idr_df[(idr_df["Start"] <= start) & (idr_df["End"] >= end)]
    if hit.empty:
        return None
    # if overlapping/duplicated IDRs ever existed, pick the smallest containing interval
    hit = hit.copy()
    hit["Span"] = hit["End"] - hit["Start"]
    best = hit.sort_values("Span").iloc[0]
    return best.to_dict()

# -------- explode ELM table to one row per interval --------
rows = []
for _, r in elm.iterrows():
    elm_name = r.get("Elm Name", "")
    instances = split_instances(r.get("Instances (Matched Sequence)", ""))
    intervals = parse_intervals(r.get("Positions", ""))

    # Pair intervals with instances by index (ELM output order matches)
    # If counts differ, we still keep what we can.
    n = max(len(intervals), len(instances))
    for i in range(n):
        s, e = intervals[i] if i < len(intervals) else (None, None)
        inst = instances[i] if i < len(instances) else ""

        if s is None:
            continue

        idr_hit = find_idr_containing_interval(s, e, idr)
        if idr_hit is None:
            continue  # not inside any IDR

        rows.append({
            "Elm Name": elm_name,
            "Matched Sequence": inst,
            "Hit Start": s,
            "Hit End": e,
            "Hit Length": e - s + 1,
            "IDR": idr_hit.get("IDR"),
            "IDR Start": idr_hit.get("Start"),
            "IDR End": idr_hit.get("End"),
            "IDR Length": idr_hit.get("Length"),
            "IDR Average_IUPRED": idr_hit.get("Average_IUPRED"),
            "Elm Description": r.get("Elm Description", ""),
            "Cell Compartment": r.get("Cell Compartment", ""),
            "Pattern": r.get("Pattern", ""),
        })

out = pd.DataFrame(rows)

# Optional: sort nicely
if not out.empty:
    out = out.sort_values(["Hit Start", "Elm Name"]).reset_index(drop=True)

out.to_csv(OUT_TSV, sep="\t", index=False)
