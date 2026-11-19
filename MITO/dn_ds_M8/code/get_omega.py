#!/usr/bin/env python3

from pathlib import Path
import re
import csv

ROOT = Path("/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision/dnds_results_rev/M8_vs_M8a_icode_3")
OUT = ROOT / "M8_beta_p_q_omega.csv"

pattern = re.compile(
    r"Parameters in M8.*?\n\s*p0\s*=\s*[\d.]+\s+p\s*=\s*([\d.Ee+-]+)\s+q\s*=\s*([\d.Ee+-]+)",
    re.S
)

rows = []

for mlc in sorted(ROOT.glob("*/M8/*_M8.mlc")):
    gene = mlc.parts[-3]
    text = mlc.read_text(errors="ignore")

    m = pattern.search(text)

    if m:
        p = float(m.group(1))
        q = float(m.group(2))
        omega = p / (p + q)
        rows.append([gene, p, q, omega])
    else:
        rows.append([gene, "NA", "NA", "NA"])

with OUT.open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["gene", "p", "q", "omega_p_over_p_plus_q"])
    writer.writerows(rows)

print(f"Saved: {OUT}")
print(f"Genes processed: {len(rows)}")
