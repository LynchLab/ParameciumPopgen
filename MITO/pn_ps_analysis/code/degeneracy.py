#!/usr/bin/env python3

import os
import multiprocessing

from pathlib import Path
from Bio import AlignIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio.Data import CodonTable
from collections import Counter


# ============================================================
# CONFIGURATION
# ============================================================

PNPS_ROOT = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/"
    "pn_ps_new/new_pnps_rev"
)

N_PROCESSES = 6

MIN_CONSENSUS = 0.6

OVERWRITE = True

CODON_FOLDER = "codon_alignment"

OUTPUT_FOLDER = "degeneracy_result"


# ============================================================
# GENETIC CODE: PARAMECIUM MITOCHONDRIA
# ============================================================

genetic_code_id = 4

ctab = CodonTable.unambiguous_dna_by_id[
    genetic_code_id
]

start_codons = [
    c for c in ctab.start_codons
    if c != "TTA"
] + ["GTA"]

stop_codons = ctab.stop_codons

print(f"Using Genetic Code ID: {genetic_code_id}")
print(f"Start codons: {start_codons}")
print(f"Stop codons: {stop_codons}")


# ============================================================
# CONSENSUS SEQUENCE
# ============================================================

def consensus(aln, minc=MIN_CONSENSUS):

    ncol = aln.get_alignment_length()

    cons = ""

    for i in range(ncol):

        column = [
            record.seq[i]
            for record in aln
        ]

        freq = Counter(column)

        top, count = freq.most_common(1)[0]

        if count / len(column) >= minc:

            cons += top

        else:

            cons += "N"

    return SeqRecord(
        Seq(cons),
        id="Consensus"
    )


# ============================================================
# SPLIT NUCLEOTIDE SEQUENCE INTO CODONS
# ============================================================

def n2c(nuc_seq):

    seq = str(nuc_seq).upper()

    return [

        seq[i:i+3]

        for i in range(0, len(seq), 3)

        if len(seq[i:i+3]) == 3

    ]


# ============================================================
# BUILD CODON DEGENERACY TABLE
# ============================================================

def sitedegen(ct=ctab, nucs="ACGT"):

    ixs = range(3)

    table = ct.forward_table

    codons = table.keys()

    out = {
        k: () for k in codons
    }

    for codon in codons:

        aa = table[codon]

        f = [
            0 for _ in ixs
        ]

        for i in ixs:

            altc = [

                "".join([

                    n if x == i else codon[x]

                    for x in ixs

                ])

                for n in nucs

            ]

            alta = [

                table[c]

                for c in altc

                if c not in stop_codons
                and c in table

            ]

            f[i] = (

                Counter(alta).most_common(1)[0][1]

                if alta else 0

            )

        out[codon] = f

    return out


degen_tab = sitedegen()

print("Codon degeneracy table built.")


# ============================================================
# COMPUTE DEGENERACY FOR ONE GENE
# ============================================================

def get_dseq(fin, fout, dtab=degen_tab):

    if os.path.exists(fout) and not OVERWRITE:

        print(
            f"[SKIP] Already exists: {fout}"
        )

        return False

    try:

        aln = AlignIO.read(
            fin,
            "fasta"
        )

    except Exception as e:

        print(
            f"[ERROR] Could not parse {fin}: {e}"
        )

        return False


    # --------------------------------------------------------
    # VALIDATE ALIGNMENT
    # --------------------------------------------------------

    aln_length = aln.get_alignment_length()

    if aln_length == 0:

        print(
            f"[ERROR] Empty alignment: {fin}"
        )

        return False

    if aln_length % 3 != 0:

        print(
            f"[ERROR] Alignment length not divisible "
            f"by 3: {fin}"
        )

        return False


    # --------------------------------------------------------
    # GENERATE CONSENSUS
    # --------------------------------------------------------

    conseq = consensus(
        aln,
        minc=MIN_CONSENSUS
    )

    codons = n2c(
        conseq.seq
    )


    # --------------------------------------------------------
    # ASSIGN DEGENERACY
    # --------------------------------------------------------

    dlist = [

        dtab.get(
            codon,
            ["0", "0", "0"]
        )

        for codon in codons

    ]

    dseq = "".join(

        str(i)

        for triplet in dlist

        for i in triplet

    )


    # --------------------------------------------------------
    # VALIDATE DEGENERACY LENGTH
    # --------------------------------------------------------

    if len(dseq) != aln_length:

        print(
            f"[ERROR] Degeneracy length mismatch: {fin}"
        )

        print(
            f"Alignment length: {aln_length}"
        )

        print(
            f"Degeneracy length: {len(dseq)}"
        )

        return False


    # --------------------------------------------------------
    # SAVE DEGENERACY
    # --------------------------------------------------------

    with open(fout, "w") as f:

        f.write(dseq + "\n")


    # --------------------------------------------------------
    # REPORT DEGENERACY COUNTS
    # --------------------------------------------------------

    counts = Counter(dseq)

    print(

        f"[DONE] {Path(fin).name:<30} "
        f"Samples={len(aln):<4} "
        f"Length={aln_length:<6} "
        f"0={counts.get('0', 0):<6} "
        f"1={counts.get('1', 0):<6} "
        f"2={counts.get('2', 0):<6} "
        f"3={counts.get('3', 0):<6} "
        f"4={counts.get('4', 0):<6}"

    )

    return True


# ============================================================
# EXTRACT GENE NAME
# ============================================================

def gene_from_fname(fname):

    if fname.endswith("_codon_aligned.fna"):

        return fname[
            :-len("_codon_aligned.fna")
        ]

    if fname.endswith(".fna"):

        return fname[:-4]

    return Path(fname).stem


# ============================================================
# PROCESS ONE SPECIES OR CLADE
# ============================================================

def process_species(species_dir):

    species_name = species_dir.name

    # Same folder names for all species and clades

    codon_dir = (
        species_dir / CODON_FOLDER
    )

    output_dir = (
        species_dir / OUTPUT_FOLDER
    )

    if not codon_dir.is_dir():

        print(
            f"[SKIP] {species_name}: "
            f"no {CODON_FOLDER}/"
        )

        return None

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )


    # --------------------------------------------------------
    # FIND CODON ALIGNMENTS
    # --------------------------------------------------------

    alignment_files = sorted(

        codon_dir.glob(
            "*_codon_aligned.fna"
        )

    )

    if not alignment_files:

        print(
            f"[SKIP] {species_name}: "
            "no codon alignment files"
        )

        return None


    # --------------------------------------------------------
    # PREPARE INPUT AND OUTPUT FILES
    # --------------------------------------------------------

    flist = []

    for fasta in alignment_files:

        gene = gene_from_fname(
            fasta.name
        )

        outfile = (
            output_dir / f"{gene}.txt"
        )

        flist.append(

            (
                str(fasta),
                str(outfile)
            )

        )


    print("\n" + "=" * 100)

    print(f"PROCESSING: {species_name}")

    print("=" * 100)

    print(f"Input directory : {codon_dir}")

    print(f"Output directory: {output_dir}")

    print(f"Genes found     : {len(flist)}")


    # --------------------------------------------------------
    # PARALLEL DEGENERACY CALCULATION
    # --------------------------------------------------------

    with multiprocessing.Pool(

        processes=N_PROCESSES

    ) as pool:

        results = pool.starmap(
            get_dseq,
            flist
        )


    successful = sum(
        result is True
        for result in results
    )

    unsuccessful = (
        len(flist) - successful
    )

    print("\nSpecies summary:")

    print(f"Species    : {species_name}")

    print(f"Input genes: {len(flist)}")

    print(f"Successful : {successful}")

    print(f"Not written: {unsuccessful}")

    return {

        "Species": species_name,

        "Input_genes": len(flist),

        "Successful": successful,

        "Not_written": unsuccessful

    }


# ============================================================
# MAIN
# ============================================================

def main():

    if not PNPS_ROOT.is_dir():

        raise SystemExit(
            f"Missing root directory: {PNPS_ROOT}"
        )

    summary_rows = []

    species_dirs = sorted(

        p for p in PNPS_ROOT.iterdir()

        if p.is_dir()

        and (p / CODON_FOLDER).is_dir()

    )

    print("\n" + "=" * 100)

    print("DEGENERACY ANALYSIS")

    print("=" * 100)

    print(f"Root directory     : {PNPS_ROOT}")

    print(f"Datasets found     : {len(species_dirs)}")

    print(f"Consensus threshold: {MIN_CONSENSUS}")

    print(f"Processes          : {N_PROCESSES}")

    print(f"Overwrite existing : {OVERWRITE}")


    # --------------------------------------------------------
    # PROCESS ALL SPECIES AND CLADES
    # --------------------------------------------------------

    for species_dir in species_dirs:

        result = process_species(
            species_dir
        )

        if result is not None:

            summary_rows.append(
                result
            )


    # --------------------------------------------------------
    # SAVE SUMMARY
    # --------------------------------------------------------

    summary_file = (
        PNPS_ROOT /
        "degeneracy_summary.tsv"
    )

    with open(summary_file, "w") as out:

        out.write(

            "Species\t"
            "Input_genes\t"
            "Successful\t"
            "Not_written\n"

        )

        for row in summary_rows:

            out.write(

                f"{row['Species']}\t"
                f"{row['Input_genes']}\t"
                f"{row['Successful']}\t"
                f"{row['Not_written']}\n"

            )


    # --------------------------------------------------------
    # PRINT FINAL SUMMARY
    # --------------------------------------------------------

    print("\n" + "=" * 100)

    print("FINAL DEGENERACY SUMMARY")

    print("=" * 100)

    print(

        f"{'Species':<30}"
        f"{'Input genes':>15}"
        f"{'Successful':>15}"
        f"{'Not written':>15}"

    )

    print("-" * 75)

    for row in summary_rows:

        print(

            f"{row['Species']:<30}"
            f"{row['Input_genes']:>15}"
            f"{row['Successful']:>15}"
            f"{row['Not_written']:>15}"

        )

    print("-" * 75)

    print(

        f"{'TOTAL':<30}"

        f"{sum(r['Input_genes'] for r in summary_rows):>15}"

        f"{sum(r['Successful'] for r in summary_rows):>15}"

        f"{sum(r['Not_written'] for r in summary_rows):>15}"

    )

    print("\nSummary saved:", summary_file)

    print("\nAll done.")


if __name__ == "__main__":

    main()
