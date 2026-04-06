from pathlib import Path
import xml.etree.ElementTree as ET


def scanprosite_xml_to_tsv(xml_path: str, out_tsv: str,
                           acc="Q9BYB0", name="SHAN3_HUMAN", length=1806):
    """
    Convert ScanProsite XML (matches) into a clean TSV:
    Hit, Start, End, Length, Signature_AC, Score, Level
    """
    xml_path = Path(xml_path)
    out_tsv = Path(out_tsv)

    tree = ET.parse(xml_path)
    root = tree.getroot()

    # ScanProsite uses a default namespace in <matchset xmlns="urn:expasy:scanprosite">
    ns = {"sp": "urn:expasy:scanprosite"}

    matches = root.findall(".//sp:match", ns)
    if not matches:
        raise ValueError("No <match> elements found. Check XML/namespace.")

    lines = []
    lines.append(f"# UniProt: {acc}\tName: {name}\tLength: {length}")
    lines.append("Hit\tStart\tEnd\tLength\tSignature_AC\tScore\tLevel")

    for i, m in enumerate(matches, start=1):
        start = int(m.findtext("sp:start", default="", namespaces=ns))
        stop = int(m.findtext("sp:stop", default="", namespaces=ns))
        sig = m.findtext("sp:signature_ac", default="", namespaces=ns)
        score = m.findtext("sp:score", default="", namespaces=ns)
        level = m.findtext("sp:level", default="", namespaces=ns)

        hit_len = stop - start + 1
        lines.append(f"{i}\t{start}\t{stop}\t{hit_len}\t{sig}\t{score}\t{level}")

    out_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(out_tsv)


tsv_path = scanprosite_xml_to_tsv(
    xml_path="../results/Q9BYB0/Q9BYB0_prosite.xml",
    out_tsv="results/Q9BYB0/Q9BYB0_prosite_hits.tsv",
    acc="Q9BYB0",
    name="SHAN3_HUMAN",
    length=1806
)
print("Saved:", tsv_path)
