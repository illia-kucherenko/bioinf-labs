import math
from pathlib import Path

def trunc2(val):
    return math.trunc(val * 100) / 100

def read_fasta(fasta_dir):
    """Read the first sequence from the first FASTA file in fasta_dir."""
    fasta_files = sorted(
        p for p in Path(fasta_dir).iterdir()
        if p.is_file() and p.suffix.lower() in {".fasta", ".fa", ".fna"}
    )
    if not fasta_files:
        raise FileNotFoundError(f"No FASTA file found in {fasta_dir}")

    seq_parts = []
    with fasta_files[0].open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seq_parts:
                    break
                continue
            seq_parts.append(line.upper())
    return "".join(seq_parts)

motifs = [
    "ATTCCGAAGTG",
    "TACGCAATCGA",
    "CGTGCTTACAG",
    "GTAATCTGAGC",
    "TGATCAGGCTA",
    "GACCTAAGGAT",
    "TCGATATGCCG",
]

target_seq = read_fasta(Path(__file__).resolve().parent / "FASTA")
bases = ["A", "C", "G", "T"]
num_seqs = len(motifs)
motif_len = len(motifs[0])
window_size = motif_len
spacing = 1

# 1. Count Matrix
counts = {b: [0] * motif_len for b in bases}
for seq in motifs:
    for i, base in enumerate(seq):
        counts[base][i] += 1

# 2. Frequency Matrix (truncated to 2 decimal places)
freqs = {b: [trunc2(c / num_seqs) for c in counts[b]] for b in bases}

# 3. Log-Likelihood PWM (truncated to 2 decimal places, -20 for 0)
pwm = {b: [] for b in bases}
for b in bases:
    for f in freqs[b]:
        if f == 0:
            pwm[b].append(-20.0)
        else:
            pwm[b].append(trunc2(math.log(f / 0.25)))

print("Position Weight Matrix (Log-Likelihood):")
print("   " + " ".join(f"{i+1:>6}" for i in range(motif_len)))
for b in bases:
    print(f"{b}: " + " ".join(f"{val:>6.2f}" for val in pwm[b]))

print("\nSliding Window Scores on S:")
for i in range(0, len(target_seq) - window_size + 1, spacing):
    window = target_seq[i : i + window_size]
    score = sum(pwm[base][pos] for pos, base in enumerate(window))
    print(f"S_{i+1} ({window}): {score:.2f}")