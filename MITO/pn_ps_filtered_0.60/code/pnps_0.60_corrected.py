
#!/usr/bin/env python3
"""Calculate pN/pS from codon alignments retaining ancestral dN/dS sites
with posterior probability >= 0.60.

Input:  <BASE>/<species>/codon_alignment_retained_0.60/*_codon_aligned.fna
Map:    <BASE>/<species>/retained_sites_0.60/<gene>_site_mapping.tsv
Output: <BASE>/<species>/pnps_retained_0.60/{consensus,sites,sites_detail,
        pairwise,pairwise_detail,pairwise_across_genes,summaries}/

Important: differences between two codons are counted as one codon-level
synonymous or nonsynonymous event, matching the older pnps_3.py convention.
This is not a multiple-hit-corrected evolutionary distance estimator.
"""

from pathlib import Path
from itertools import combinations
from collections import Counter, defaultdict
import csv
import math

import pandas as pd
from Bio import SeqIO
from Bio.Data import CodonTable

# ============================================================
# CONFIGURATION
# ============================================================
BASE_ROOT = Path(
    "/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/rev_pn_ps_sites_0.60/rev_corrected"
)
INPUT_NAME = "codon_alignment_retained_0.60"
OUTPUT_NAME = "pnps_retained_0.60"
GENETIC_CODE_ID = 4
MIN_CONS_FRAC = 0.60
SAVE_PAIRWISE_CODON_TABLES = False

# Safety: do not analyze an alignment without a matching retained site report.
REQUIRE_MAPPING_REPORT = True

# Stop if masked input doesn't agree with mapping report.
VALIDATE_MASK = True

ctab = CodonTable.unambiguous_dna_by_id[GENETIC_CODE_ID]
AA_TABLE = ctab.forward_table
STOP_CODONS = set(ctab.stop_codons)
START_CODONS = (set(ctab.start_codons) - {"TTA"}) | {"GTA"}
NUCS = "ACGT"


# ============================================================
# CODON / SEQUENCE HELPERS
# ============================================================
def codons_of(seq):
    s = str(seq).upper().replace(".", "-")
    if len(s) % 3 != 0:
        raise ValueError(f"Sequence length {len(s)} is not divisible by three")

    codons = [s[i:i + 3] for i in range(0, len(s), 3)]

    for i, codon in enumerate(codons, 1):
        if "-" in codon and codon != "---":
            raise ValueError(
                f"Partial-codon gap at alignment codon {i}: {codon}"
            )

    return codons


def translate_codon(codon, is_start=False):
    c = codon.upper()

    if len(c) != 3 or any(x not in NUCS for x in c):
        return None

    if c in STOP_CODONS:
        return None

    if is_start and c in START_CODONS:
        return "M"

    return AA_TABLE.get(c)


def codon_opportunities(codon, is_start=False):
    """Nei-Gojobori-style synonymous and nonsynonymous opportunities.

    For every nucleotide position, evaluate three alternative bases.
    Changes yielding stop codons count in the nonsynonymous complement,
    as in the original pnps_3.py script.
    """
    aa0 = translate_codon(codon, is_start)

    if aa0 is None:
        return None

    syn_total = 0.0
    non_total = 0.0
    details = []

    for pos in range(3):
        syn_count = 0
        mutated_codons = []
        mutated_aas = []
        changed_aas = []

        for n in NUCS:
            if n == codon[pos]:
                continue

            alt = codon[:pos] + n + codon[pos + 1:]
            alt_aa = translate_codon(alt, is_start)

            mutated_codons.append(alt)
            mutated_aas.append(alt_aa if alt_aa else "Stop/NA")

            if alt_aa == aa0:
                syn_count += 1
            elif alt_aa is not None:
                changed_aas.append(alt_aa)

        non_count = 3 - syn_count

        syn_total += syn_count / 3.0
        non_total += non_count / 3.0

        details.append({
            "Position in Codon": pos + 1,
            "Original Codon": codon,
            "Original AA": aa0,
            "Mutated Codons": "; ".join(mutated_codons),
            "Mutated AAs": ", ".join(mutated_aas),
            "Changed AAs": ", ".join(sorted(set(changed_aas))),
            "Synonymous Fraction":
                f"{syn_count}/3 = {syn_count / 3:.6f}",
            "Non-synonymous Fraction":
                f"{non_count}/3 = {non_count / 3:.6f}",
        })

    return syn_total, non_total, details


def consensus_codons(codon_arrays, min_frac=MIN_CONS_FRAC):
    """Consensus by codon, not nucleotide (avoids chimeric codons)."""
    if not codon_arrays:
        return []

    n_codons = len(codon_arrays[0])
    out = []

    for idx in range(n_codons):
        col = [arr[idx] for arr in codon_arrays]

        # The denominator is all isolates (including missing data), so the
        # threshold retains the meaning of MIN_CONS_FRAC from pnps_3.py.
        valid = [
            c for c in col
            if translate_codon(c, idx == 0) is not None
        ]

        if not valid:
            out.append("NNN")
            continue

        winner, n = Counter(valid).most_common(1)[0]

        out.append(
            winner if n / len(col) >= min_frac else "NNN"
        )

    return out


def safe_divide(n, d):
    return n / d if d > 0 else float("nan")


def mean_or_nan(values):
    good = [x for x in values if math.isfinite(x)]
    return sum(good) / len(good) if good else float("nan")


def read_mapping(path):
    """Read accepted, 1-based PNPS alignment codon positions."""

    if not path.exists():
        raise FileNotFoundError(
            f"Missing mapping report: {path}"
        )

    retained = set()

    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if (
            not reader.fieldnames
            or not {"pnps_codon_index", "status"}.issubset(reader.fieldnames)
        ):
            raise ValueError(
                f"Malformed mapping report: {path}"
            )

        for row in reader:
            if row["status"] == "MAPPED":
                pos = int(row["pnps_codon_index"])

                if pos in retained:
                    raise ValueError(
                        f"Duplicate retained position {pos}: {path}"
                    )

                retained.add(pos)

    if not retained:
        raise ValueError(
            f"No retained positions in {path}"
        )

    return retained


def load_and_validate_alignment(path, retained):
    records = list(SeqIO.parse(str(path), "fasta"))

    if not records:
        raise ValueError("No sequences")

    if len({r.id for r in records}) != len(records):
        raise ValueError("Duplicate sequence IDs")

    arrays = [
        codons_of(r.seq)
        for r in records
    ]

    if len({len(a) for a in arrays}) != 1:
        raise ValueError(
            "Alignment sequences have unequal lengths"
        )

    total = len(arrays[0])

    if retained is not None:
        if max(retained) > total or min(retained) < 1:
            raise ValueError(
                "Retained site outside codon alignment"
            )

        if VALIDATE_MASK:
            for r, codons in zip(records, arrays):
                for idx, codon in enumerate(codons, 1):
                    if idx not in retained and codon != "NNN":
                        raise ValueError(
                            f"{r.id}: excluded codon {idx} "
                            f"is {codon!r}, not NNN"
                        )

    return records, arrays


# ============================================================
# PER-GENE CALCULATION
# ============================================================
def calculate_gene(species, gene, fasta, outdir, retained):
    records, arrays = load_and_validate_alignment(
        fasta, retained
    )

    n_total = len(arrays[0])

    retained = (
        set(retained)
        if retained is not None
        else set(range(1, n_total + 1))
    )

    cons = consensus_codons(arrays)

    (outdir / "consensus").mkdir(
        parents=True, exist_ok=True
    )
    (outdir / "sites").mkdir(
        parents=True, exist_ok=True
    )
    (outdir / "sites_detail").mkdir(
        parents=True, exist_ok=True
    )
    (outdir / "pairwise").mkdir(
        parents=True, exist_ok=True
    )
    (outdir / "summaries").mkdir(
        parents=True, exist_ok=True
    )

    (outdir / "consensus" / f"{gene}_consensus.fna").write_text(
        f">{gene}_consensus\n{''.join(cons)}\n"
    )

    # Informational consensus-level opportunities:
    # only sites included by the ancestral filter,
    # with a valid consensus codon.
    cons_syn = cons_non = 0.0
    cons_sites = 0
    site_detail = []

    for idx in sorted(retained):
        codon = cons[idx - 1]
        result = codon_opportunities(
            codon,
            is_start=(idx == 1)
        )

        if result is None:
            continue

        s, n, details = result

        cons_syn += s
        cons_non += n
        cons_sites += 1

        for d in details:
            site_detail.append({
                "Species": species,
                "Gene": gene,
                "Codon #": cons_sites,
                "Alignment Codon #": idx,
                **d,
            })

    pd.DataFrame(
        site_detail,
        columns=[
            "Species",
            "Gene",
            "Codon #",
            "Alignment Codon #",
            "Position in Codon",
            "Original Codon",
            "Original AA",
            "Mutated Codons",
            "Mutated AAs",
            "Changed AAs",
            "Synonymous Fraction",
            "Non-synonymous Fraction",
        ]
    ).to_csv(
        outdir / "sites_detail" /
        f"{gene}_codon_mutation_table.csv",
        index=False
    )

    pd.DataFrame([{
        "Species": species,
        "Gene": gene,
        "Synonymous Sites": cons_syn,
        "Non-synonymous Sites": cons_non,
        "Retained_Codons": len(retained),
        "Consensus_Analyzable_Codons": cons_sites,
    }]).to_csv(
        outdir / "sites" / f"{gene}_sites.csv",
        index=False
    )

    pair_rows = []

    agg = defaultdict(
        lambda: {
            "Synonymous": 0,
            "Non-synonymous": 0,
            "Identical": 0,
            "Ignored": 0,
            "Total Codons": 0,
            "GenesUsed": 0
        }
    )

    if len(records) >= 2:
        for i, j in combinations(range(len(records)), 2):
            id1 = records[i].id.split()[0].replace("__", "_")
            id2 = records[j].id.split()[0].replace("__", "_")

            key = tuple(sorted((id1, id2)))

            syn = nonsyn = identical = ignored = 0
            syn_sites = non_sites = 0.0
            analyzed_codons = 0
            codon_detail = []

            # Process only retained positions.
            # Both pairwise classification and opportunity denominators
            # require valid codons in both isolates and a valid consensus
            # codon at the same alignment position.
            for idx in sorted(retained):
                c1 = arrays[i][idx - 1]
                c2 = arrays[j][idx - 1]
                ref = cons[idx - 1]

                # Never assign start to the first KEPT codon.
                is_start = (idx == 1)

                a1 = translate_codon(c1, is_start)
                a2 = translate_codon(c2, is_start)

                opportunities = codon_opportunities(
                    ref, is_start
                )

                if (
                    a1 is None
                    or a2 is None
                    or opportunities is None
                ):
                    ignored += 1
                    cls = "Ignored"
                    why = "invalid_pair_or_consensus_codon"

                else:
                    s, n, _ = opportunities

                    syn_sites += s
                    non_sites += n
                    analyzed_codons += 1

                    why = ""

                    if c1 == c2:
                        identical += 1
                        cls = "Identical"

                    elif a1 == a2:
                        syn += 1
                        cls = "Synonymous"

                    else:
                        nonsyn += 1
                        cls = "Non-synonymous"

                if SAVE_PAIRWISE_CODON_TABLES:
                    codon_detail.append({
                        "Codon # (alignment)": idx,
                        "Seq1 Codon": c1,
                        "Seq2 Codon": c2,
                        "Consensus Codon": ref,
                        "Seq1 AA": a1 or "",
                        "Seq2 AA": a2 or "",
                        "Classification": cls,
                        "IgnoreReason": why,
                    })

            p_s = safe_divide(syn, syn_sites)
            p_n = safe_divide(nonsyn, non_sites)

            ratio = (
                p_n / p_s
                if (
                    math.isfinite(p_s)
                    and p_s > 0
                    and math.isfinite(p_n)
                )
                else float("nan")
            )

            pair_rows.append({
                "Species": species,
                "Gene": gene,
                "Pair": f"{key[0]}_vs_{key[1]}",
                "Synonymous": syn,
                "Non-synonymous": nonsyn,
                "Identical": identical,
                "Ignored": ignored,
                "TotalCodons": len(retained),
                "Codons_Analyzed": analyzed_codons,
                "Synonymous_Sites": syn_sites,
                "NonSyn_Sites": non_sites,
                "pS": p_s,
                "pN": p_n,
                "pN_pS": ratio,
            })

            v = agg[key]

            v["Synonymous"] += syn
            v["Non-synonymous"] += nonsyn
            v["Identical"] += identical
            v["Ignored"] += ignored
            v["Total Codons"] += len(retained)
            v["GenesUsed"] += 1

            if SAVE_PAIRWISE_CODON_TABLES:
                detail_dir = (
                    outdir / "pairwise_detail" / gene
                )

                detail_dir.mkdir(
                    parents=True,
                    exist_ok=True
                )

                pd.DataFrame(codon_detail).to_csv(
                    detail_dir /
                    f"{key[0]}_vs_{key[1]}_codons.csv",
                    index=False
                )

    pair_cols = [
        "Species",
        "Gene",
        "Pair",
        "Synonymous",
        "Non-synonymous",
        "Identical",
        "Ignored",
        "TotalCodons",
        "Codons_Analyzed",
        "Synonymous_Sites",
        "NonSyn_Sites",
        "pS",
        "pN",
        "pN_pS",
    ]

    df = pd.DataFrame(
        pair_rows,
        columns=pair_cols
    )

    df.to_csv(
        outdir / "pairwise" /
        f"{gene}_pairwise_summary.csv",
        index=False
    )

    mean_ds = (
        df["Synonymous"].mean()
        if len(df)
        else float("nan")
    )

    mean_dn = (
        df["Non-synonymous"].mean()
        if len(df)
        else float("nan")
    )

    mean_ps = (
        mean_or_nan(df["pS"].tolist())
        if len(df)
        else float("nan")
    )

    mean_pn = (
        mean_or_nan(df["pN"].tolist())
        if len(df)
        else float("nan")
    )

    mean_ratio = (
        mean_pn / mean_ps
        if (
            math.isfinite(mean_ps)
            and mean_ps > 0
            and math.isfinite(mean_pn)
        )
        else float("nan")
    )

    gene_summary = {
        "Species": species,
        "Gene": gene,
        "Pairs": len(df),
        "Retained_Codons": len(retained),
        "Consensus_Analyzable_Codons": cons_sites,
        "Synonymous_Sites": cons_syn,
        "NonSyn_Sites": cons_non,
        "Mean_Ds": mean_ds,
        "Mean_Dn": mean_dn,
        "Mean_pS": mean_ps,
        "Mean_pN": mean_pn,
        "pN_over_pS": mean_ratio,
        "Pairs_pN_defined": int(
            df["pN"].notna().sum()
        ),
        "Pairs_pS_defined": int(
            df["pS"].notna().sum()
        ),
        "Pairs_ratio_defined": int(
            df["pN_pS"].notna().sum()
        ),
    }

    return gene_summary, agg


# ============================================================
# ALL SPECIES
# ============================================================
def main():

    species_dirs = [
        p for p in sorted(BASE_ROOT.iterdir())
        if p.is_dir() and (p / INPUT_NAME).is_dir()
    ]

    if not species_dirs:
        raise SystemExit(
            f"No species containing {INPUT_NAME} "
            f"under {BASE_ROOT}"
        )

    combined = []
    failures = []

    for species_dir in species_dirs:

        species = species_dir.name
        outdir = species_dir / OUTPUT_NAME

        gene_files = sorted(
            (species_dir / INPUT_NAME).glob(
                "*_codon_aligned.fna"
            )
        )

        print(
            f"\n[{species}] "
            f"{len(gene_files)} filtered gene alignments"
        )

        summaries = []

        cross_gene = defaultdict(
            lambda: {
                "Synonymous": 0,
                "Non-synonymous": 0,
                "Identical": 0,
                "Ignored": 0,
                "Total Codons": 0,
                "GenesUsed": 0
            }
        )

        for fasta in gene_files:

            gene = fasta.name[
                :-len("_codon_aligned.fna")
            ]

            report = (
                species_dir /
                "retained_sites_0.60" /
                f"{gene}_site_mapping.tsv"
            )

            try:

                retained = (
                    read_mapping(report)
                    if REQUIRE_MAPPING_REPORT
                    else None
                )

                row, gene_agg = calculate_gene(
                    species,
                    gene,
                    fasta,
                    outdir,
                    retained
                )

                summaries.append(row)
                combined.append(row)

                for pair, vals in gene_agg.items():
                    for field in vals:
                        cross_gene[pair][field] += vals[field]

                print(
                    f"  OK {gene}: "
                    f"retained={row['Retained_Codons']}, "
                    f"pairs={row['Pairs']}"
                )

            except Exception as exc:

                print(
                    f"  SKIP {gene}: {exc}"
                )

                failures.append({
                    "Species": species,
                    "Gene": gene,
                    "Reason": str(exc)
                })

        if summaries:

            (outdir / "summaries").mkdir(
                parents=True,
                exist_ok=True
            )

            pd.DataFrame(summaries).sort_values(
                ["Species", "Gene"]
            ).to_csv(
                outdir /
                "summaries" /
                f"{species}_pnps_mean_summary.csv",
                index=False
            )

        if cross_gene:

            (outdir / "pairwise_across_genes").mkdir(
                parents=True,
                exist_ok=True
            )

            pd.DataFrame([
                {
                    "Species": species,
                    "SamplePair": f"{a}_vs_{b}",
                    **v
                }
                for (a, b), v in sorted(
                    cross_gene.items()
                )
            ]).to_csv(
                outdir /
                "pairwise_across_genes" /
                f"{species}_sample_pairwise_summary.csv",
                index=False
            )

    if combined:

        df = pd.DataFrame(combined)

        df.to_csv(
            BASE_ROOT /
            "pnps_retained_0.60_mean_summary_all_species.csv",
            index=False
        )

        df.dropna(
            subset=["pN_over_pS"]
        ).to_csv(
            BASE_ROOT /
            "pnps_retained_0.60_mean_summary_all_species_no_missing_ratio.csv",
            index=False
        )

    pd.DataFrame(
        failures,
        columns=["Species", "Gene", "Reason"]
    ).to_csv(
        BASE_ROOT /
        "pnps_retained_0.60_failures.csv",
        index=False
    )

    print(
        f"\nDone: {len(combined)} gene-species analyses; "
        f"{len(failures)} skipped"
    )

    print(
        f"Results under {BASE_ROOT}/"
        f"<species>/{OUTPUT_NAME}/"
    )


if __name__ == "__main__":
    main()

