#!/usr/bin/env python3

from pathlib import Path
import csv
import re
import math
import shutil
from datetime import datetime

# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path(".")

THRESHOLD = 0.60

INNAME = "closest_node_codonprob_by_site.csv"

OUTDIR = BASE / "filtered_sites"

EXCLUDE_MISSING = True

SUMMARY_CSV = BASE / "filtered_sites_0.60_summary.csv"


# ============================================================
# SPECIES LABEL NORMALIZATION
# ============================================================

def species_key_from_header(colname):

    x = colname.strip()

    x = re.sub(r"\s+Node$", "", x)

    x = re.sub(r"-\d+$", "", x)

    x = re.sub(r"^\d+_", "", x)

    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", x):
        raise ValueError(f"Invalid species label: {colname}")

    return x


# ============================================================
# PARSE ANCESTRAL PROBABILITY
# ============================================================

def parse_prob(cell):

    if cell is None:
        return None

    cell = str(cell).strip()

    if not cell:
        return None

    parts = cell.split()

    if len(parts) < 2:
        return None

    try:
        prob = float(parts[-1])
    except ValueError:
        return None

    # Reject NaN and infinite probabilities.
    if not math.isfinite(prob):
        return None

    # Probabilities must be between 0 and 1.
    if not 0.0 <= prob <= 1.0:
        return None

    return prob


# ============================================================
# BACKUP EXISTING RESULTS
# ============================================================

def backup_existing_filtered_sites():

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")

    if OUTDIR.exists():

        backup = BASE / (
            f"filtered_sites_backup_before_prob0.60_{stamp}"
        )

        shutil.copytree(OUTDIR, backup)

        print(f"Backed up filtered_sites/ to {backup}")

        shutil.rmtree(OUTDIR)

    if SUMMARY_CSV.exists():

        backup_csv = BASE / (
            f"filtered_sites_0.60_summary_backup_{stamp}.csv"
        )

        shutil.copy2(SUMMARY_CSV, backup_csv)


# ============================================================
# READ PROBABILITY TABLE
# ============================================================

def process_gene(prob_csv):

    lowprob_sites = {}

    missing_counts = {}

    observed_sites = set()

    invalid_zero_rows = 0

    with prob_csv.open(newline="") as f:

        rdr = csv.DictReader(f)

        if not rdr.fieldnames or "site" not in rdr.fieldnames:
            raise ValueError(f"No site column: {prob_csv}")

        species_cols = [
            c for c in rdr.fieldnames
            if c != "site"
        ]

        if not species_cols:
            raise ValueError(f"No species columns: {prob_csv}")

        column_to_species = {
            col: species_key_from_header(col)
            for col in species_cols
        }

        # Prevent accidentally merging two probability
        # columns belonging to the same species.
        keys = list(column_to_species.values())

        if len(keys) != len(set(keys)):
            raise ValueError(
                f"Duplicate species keys: {prob_csv}"
            )

        lowprob_sites = {
            sp: set()
            for sp in keys
        }

        missing_counts = {
            sp: 0
            for sp in keys
        }

        for row in rdr:

            try:
                site = int(row["site"])
            except (ValueError, TypeError):
                raise ValueError(
                    f"Invalid site coordinate: {row['site']}"
                )

            # ----------------------------------------------
            # FIX: Ignore artificial site 0.
            # Do NOT shift the remaining coordinates.
            # ----------------------------------------------

            if site == 0:
                invalid_zero_rows += 1
                continue

            if site < 0:
                raise ValueError(
                    f"Negative site coordinate: {site}"
                )

            if site in observed_sites:
                raise ValueError(
                    f"Duplicate site {site}: {prob_csv}"
                )

            observed_sites.add(site)

            for col in species_cols:

                sp = column_to_species[col]

                prob = parse_prob(row.get(col, ""))

                # Missing or invalid probabilities.
                if prob is None:

                    missing_counts[sp] += 1

                    if EXCLUDE_MISSING:
                        lowprob_sites[sp].add(site)

                    continue

                # Exclude low-confidence ancestral codons.
                if prob < THRESHOLD:
                    lowprob_sites[sp].add(site)

    if not observed_sites:
        raise ValueError(f"No valid sites: {prob_csv}")

    # Confirm positive coordinates are consecutive.
    expected_sites = set(
        range(1, max(observed_sites) + 1)
    )

    missing_sites = expected_sites - observed_sites

    if missing_sites:
        raise ValueError(
            f"Missing probability coordinates in {prob_csv}: "
            f"{sorted(missing_sites)[:20]}"
        )

    return (
        lowprob_sites,
        missing_counts,
        observed_sites,
        invalid_zero_rows
    )


# ============================================================
# MAIN
# ============================================================

def main():

    gene_tables = sorted(
        BASE.glob(f"*/{INNAME}")
    )

    if not gene_tables:
        raise FileNotFoundError(
            f"No probability tables named {INNAME}"
        )

    # Validate every input before replacing existing files.

    results = {}

    total_zero_rows = 0

    affected_genes = []

    for prob_csv in gene_tables:

        gene = prob_csv.parent.name

        (
            lowprob_sites,
            missing_counts,
            observed_sites,
            invalid_zero_rows
        ) = process_gene(prob_csv)

        results[gene] = (
            lowprob_sites,
            missing_counts,
            observed_sites,
            invalid_zero_rows
        )

        total_zero_rows += invalid_zero_rows

        if invalid_zero_rows:

            affected_genes.append(gene)

            print(
                f"[SITE 0 REMOVED] {gene}: "
                f"{invalid_zero_rows} invalid row(s)"
            )

    # Back up previous results only after validation succeeds.

    backup_existing_filtered_sites()

    OUTDIR.mkdir(exist_ok=True)

    summary_rows = []

    # ========================================================
    # WRITE EXCLUSION FILES
    # ========================================================

    for gene, result in sorted(results.items()):

        (
            lowprob_sites,
            missing_counts,
            observed_sites,
            invalid_zero_rows
        ) = result

        out_txt = OUTDIR / f"{gene}.txt"

        with out_txt.open("w") as out:

            for sp in sorted(lowprob_sites):

                sites = sorted(lowprob_sites[sp])

                # Only write nonempty exclusion lists.
                if sites:

                    site_string = "-".join(
                        str(x) for x in sites
                    )

                    out.write(f"{sp} {site_string}\n")

                # Include every species in the summary.
                summary_rows.append({

                    "gene": gene,

                    "species": sp,

                    "total_probability_sites": len(
                        observed_sites
                    ),

                    "num_filtered_sites": len(sites),

                    "num_missing_probabilities": (
                        missing_counts[sp]
                    ),

                    "num_high_confidence_sites": (
                        len(observed_sites) - len(sites)
                    ),

                    "invalid_site0_rows_removed": (
                        invalid_zero_rows
                    ),

                    "threshold": THRESHOLD,

                    "filter_file": str(out_txt)

                })

        print(
            f"[COMPLETE] {gene}: "
            f"sites={len(observed_sites)}, "
            f"species={len(lowprob_sites)}, "
            f"site0_removed={invalid_zero_rows}"
        )

    # ========================================================
    # WRITE SUMMARY
    # ========================================================

    fieldnames = [

        "gene",

        "species",

        "total_probability_sites",

        "num_filtered_sites",

        "num_missing_probabilities",

        "num_high_confidence_sites",

        "invalid_site0_rows_removed",

        "threshold",

        "filter_file"

    ]

    with SUMMARY_CSV.open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fieldnames
        )

        writer.writeheader()

        writer.writerows(summary_rows)

    # ========================================================
    # FINAL REPORT
    # ========================================================

    print("\n" + "=" * 70)

    print("ANCESTRAL PROBABILITY FILTERING COMPLETE")

    print("=" * 70)

    print("Probability threshold:", THRESHOLD)

    print("Genes processed:", len(results))

    print("Gene-species combinations:", len(summary_rows))

    print("Invalid site-0 rows removed:", total_zero_rows)

    print("Genes containing site 0:", len(affected_genes))

    print("\nAffected genes:")

    for gene in affected_genes:
        print(gene)

    print("\nOutput directory:", OUTDIR)

    print("Summary:", SUMMARY_CSV)


if __name__ == "__main__":
    main()
