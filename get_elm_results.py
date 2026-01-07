import re
import pandas as pd

url = "http://elm.eu.org/cgimodel.py?fun=smartResult&userId=QiKO8_fcIn&EXPECT_CUTOFF=100&r=1&bg=on"
tables = pd.read_html(url)

def flatten_columns(df: pd.DataFrame) -> pd.DataFrame:
    if isinstance(df.columns, pd.MultiIndex):
        df.columns = [
            " ".join([str(x).strip() for x in tup if str(x).strip() and str(x) != "nan"]).strip()
            for tup in df.columns
        ]
    else:
        df.columns = [str(c).strip() for c in df.columns]
    return df

def looks_like_elm_results_table(df: pd.DataFrame) -> bool:
    df = flatten_columns(df)
    cols = {c.lower() for c in df.columns}
    required = [
        "elm name",
        "instances",
        "positions",
        "elm description",
        "cell compartment",
        "pattern",
    ]
    hits = sum(1 for k in required if any(k in c for c in cols))
    return hits >= 4

# Select the ELM results table
candidates = []
for t in tables:
    t = flatten_columns(t.copy())
    if looks_like_elm_results_table(t):
        candidates.append(t)

if not candidates:
    raise RuntimeError("Could not find the ELM results table.")

df = candidates[0]

# --- Fix the Instances (Matched Sequence) column ---

instances_col = next(c for c in df.columns if "instances" in c.lower())
positions_col  = next(c for c in df.columns if "positions" in c.lower())

def motif_len_from_positions(pos_str: str) -> int | None:
    if not isinstance(pos_str, str):
        return None
    m = re.search(r"(\d+)\s*-\s*(\d+)", pos_str)
    if not m:
        return None
    start, end = int(m.group(1)), int(m.group(2))
    return end - start + 1 if end >= start else None

def split_instances(inst_str: str, k: int | None) -> str:
    if not isinstance(inst_str, str):
        return inst_str
    s = re.sub(r"\s+", "", inst_str)
    if not k or k <= 0 or len(s) < k:
        return inst_str
    chunks = [s[i:i+k] for i in range(0, len(s), k)]
    return ",".join(chunks)

df[instances_col] = [
    split_instances(inst, motif_len_from_positions(pos))
    for inst, pos in zip(df[instances_col], df[positions_col])
]

# --- Remove unwanted columns ---

def is_unwanted_column(col: str) -> bool:
    c = col.lower()
    return (
        "jmol" in c
        or "phi-blast" in c
        or "phi blast" in c
        or "structural filter" in c
        or c.startswith("unnamed")
        or c == ""
    )

df = df[[c for c in df.columns if not is_unwanted_column(c)]]

# Write TSV
df.to_csv("elm-results.tsv", sep="\t", index=False)
