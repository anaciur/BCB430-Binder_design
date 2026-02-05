# sequence_window.py

from dataclasses import dataclass

@dataclass
class SeqWindow:
    start: int   # 1-based, inclusive
    end: int     # 1-based, inclusive
    seq: str

def clean_sequence(seq: str) -> str:
    """Remove whitespace/newlines and make uppercase."""
    return "".join(seq.split()).upper()

def extract_window(seq: str, start: int, end: int) -> SeqWindow:
    """
    Extract a 1-based inclusive window from a protein sequence.
    Example: start=909, end=913 returns positions 909..913.
    """
    seq = clean_sequence(seq)

    if start < 1 or end < 1:
        raise ValueError("start/end must be >= 1 (1-based indexing).")
    if start > end:
        raise ValueError("start must be <= end.")
    if end > len(seq):
        raise ValueError(f"end={end} exceeds sequence length={len(seq)}.")

    # convert to 0-based slice: [start-1 : end]
    window = seq[start - 1 : end]
    return SeqWindow(start=start, end=end, seq=window)

"""
if __name__ == "__main__":
    seq = input("Paste protein amino-acid sequence: ").strip()
    start = int(input("Start position (1-based): ").strip())
    end = int(input("End position (1-based): ").strip())

    w = extract_window(seq, start, end)
    print(f"\nWindow {w.start}-{w.end} (len={len(w.seq)}):\n{w.seq}")
"""

if __name__ == "__main__":
    print("Paste protein sequence (can be multi-line). Type END on a new line when done:")
    lines = []
    while True:
        line = input().strip()
        if line.upper() == "END":
            break
        lines.append(line)
    seq = "".join(lines)

    start = int(input("Start position (1-based): ").strip())
    end = int(input("End position (1-based): ").strip())

    w = extract_window(seq, start, end)
    print(f"\nWindow {w.start}-{w.end} (len={len(w.seq)}):\n{w.seq}")
