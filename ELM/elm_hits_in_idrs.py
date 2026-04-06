import re
import pandas as pd

ELM_TSV = "elm-results.tsv"
IDR_FILE = "../results/Q9BYB0/Q9BYB0_IDRs.tsv"  # can be .tsv or .csv
OUT_TSV = "elm_hits_in_idrs.tsv"

# -------- helpers --------
pos_re = re.compile(r"(\d+)\s*-\s*(\d+)")


def clean_columns(df: pd.DataFrame) -> pd.DataFrame:
    # remove whitespace + BOM, normalize
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    return df


def read_table_auto(path: str) -> pd.DataFrame:
    """
    Read TSV/CSV robustly. sep=None triggers delimiter sniffing (python engine).
    """
    df = pd.read_csv(path, sep=None, engine="python", dtype=str)
    return clean_columns(df)


def colmap(df: pd.DataFrame) -> dict:
    return {c.lower(): c for c in df.columns}


def require_col(df: pd.DataFrame, wanted: str) -> str:
    """
    Return the real column name matching wanted (case-insensitive).
    """
    m = colmap(df)
    key = wanted.lower()
    if key not in m:
        raise KeyError(f"Missing column '{wanted}'. Found columns: {list(df.columns)}")
    return m[key]


def parse_intervals(positions_cell: str):
    return [(int(a), int(b)) for a, b in pos_re.findall(positions_cell or "")]


def split_instances(instances_cell: str):
    s = (instances_cell or "").strip()
    if not s:
        return []
    return [x.strip() for x in s.split(",") if x.strip()]


def find_idr_containing_interval(start: int, end: int, idr_df: pd.DataFrame):
    hit = idr_df[(idr_df["Start"] <= start) & (idr_df["End"] >= end)]
    if hit.empty:
        return None
    hit = hit.copy()
    hit["Span"] = hit["End"] - hit["Start"]
    best = hit.sort_values("Span").iloc[0]
    return best.to_dict()


# -------- load ELM hits --------
elm = pd.read_csv(ELM_TSV, sep="\t", dtype=str).fillna("")
elm = clean_columns(elm)

# -------- load IDR table robustly --------
idr = read_table_auto(IDR_FILE).fillna("")

# Resolve required IDR columns regardless of capitalization/spacing
start_col = require_col(idr, "Start")
end_col = require_col(idr, "End")

# Optional columns (if present)
idr_id_col = colmap(idr).get("idr", None)
len_col = colmap(idr).get("length", None)
iup_col = colmap(idr).get("average_iupred", None)

# Rename to canonical names
rename_dict = {start_col: "Start", end_col: "End"}
if idr_id_col: rename_dict[idr_id_col] = "IDR"
if len_col: rename_dict[len_col] = "Length"
if iup_col: rename_dict[iup_col] = "Average_IUPRED"
idr = idr.rename(columns=rename_dict)

# Convert Start/End to numeric
idr["Start"] = pd.to_numeric(idr["Start"], errors="coerce")
idr["End"] = pd.to_numeric(idr["End"], errors="coerce")
idr = idr.dropna(subset=["Start", "End"]).copy()
idr["Start"] = idr["Start"].astype(int)
idr["End"] = idr["End"].astype(int)

# -------- column names in ELM table (robust) --------
elm_name_col = require_col(elm, "Elm Name")
inst_col = require_col(elm, "Instances (Matched Sequence)")
pos_col = require_col(elm, "Positions")

# Optional ELM columns
desc_col = colmap(elm).get("elm description", None)
cell_col = colmap(elm).get("cell compartment", None)
pat_col = colmap(elm).get("pattern", None)

# -------- explode ELM to one row per interval and filter by IDR containment --------
rows = []
for _, r in elm.iterrows():
    elm_name = r.get(elm_name_col, "")
    instances = split_instances(r.get(inst_col, ""))
    intervals = parse_intervals(r.get(pos_col, ""))

    n = max(len(intervals), len(instances))
    for i in range(n):
        if i >= len(intervals):
            continue
        s, e = intervals[i]
        inst = instances[i] if i < len(instances) else ""

        idr_hit = find_idr_containing_interval(s, e, idr)
        if idr_hit is None:
            continue

        rows.append({
            "Elm Name": elm_name,
            "Matched Sequence": inst,
            "Hit Start": s,
            "Hit End": e,
            "Hit Length": e - s + 1,
            "IDR": idr_hit.get("IDR", ""),
            "IDR Start": idr_hit.get("Start", ""),
            "IDR End": idr_hit.get("End", ""),
            "IDR Length": idr_hit.get("Length", ""),
            "IDR Average_IUPRED": idr_hit.get("Average_IUPRED", ""),
            "Elm Description": r.get(desc_col, "") if desc_col else "",
            "Cell Compartment": r.get(cell_col, "") if cell_col else "",
            "Pattern": r.get(pat_col, "") if pat_col else "",
        })

out = pd.DataFrame(rows)
if not out.empty:
    out = out.sort_values(["Hit Start", "Elm Name"]).reset_index(drop=True)

out.to_csv(OUT_TSV, sep="\t", index=False)

import pandas as pd

df = pd.read_csv("elm_hits_in_idrs.tsv", sep="\t")

# Create a pretty aligned view (truncate long text columns so alignment stays readable)
pretty = df.copy()
for col in ["Elm Description", "Cell Compartment", "Pattern"]:
    if col in pretty.columns:
        pretty[col] = pretty[col].astype(str).str.replace(r"\s+", " ", regex=True).str.slice(0, 60)

with open("elm_hits_in_idrs.pretty.txt", "w", encoding="utf-8") as f:
    f.write(pretty.to_string(index=False))
