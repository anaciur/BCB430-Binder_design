from pathlib import Path
from Bio.ExPASy import ScanProsite


def run_scanprosite_and_save(seq: str, out_dir: str, basename: str = "prosite"):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    seq = seq.replace("*", "").strip()

    handle = ScanProsite.scan(
        seq=seq,
        mirror="https://prosite.expasy.org/",
        output="xml",
    )
    xml_text = handle.read()

    # ✅ Make sure it's a string
    if isinstance(xml_text, bytes):
        xml_text = xml_text.decode("utf-8", errors="replace")

    out_path = out_dir / f"{basename}_prosite.xml"

    # ✅ More Windows-proof write
    with open(out_path, "w", encoding="utf-8", errors="replace") as f:
        f.write(xml_text)

    print("Saving PROSITE to:", out_path)

    return out_path
