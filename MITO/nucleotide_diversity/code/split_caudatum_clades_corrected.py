#!/usr/bin/env python3

from pathlib import Path
import shutil


# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/raw_fasta"
)

INPUT_DIR = (
    BASE /
    "caudatum_fasta" /
    "oriented_like_reference"
)

OUTPUT_BASE = BASE / "corrected_clades_final"

# True: exclude C139 for sensitivity analysis
# False: retain C139

EXCLUDE_C139 = False


# ============================================================
# CORRECTED CAUDATUM CLADE A
# Reference: WCL_2-4
# Total: 27 samples
# ============================================================

CAUDATUM_A = {
    "HC7-9",
    "HC9-9a_Large",
    "HC6-15",
    "HC10-10",
    "HC6-5",
    "HC8-7",
    "HC6-16",
    "HC6-13",
    "HC6-7",
    "WCL5-4",
    "WL2-3B",
    "CO30",
    "WCL_2-4",
    "caudatum_GBE",
    "caudatum_C104",
    "WCL_2-15",
    "WCL8-15",
    "WL5-2C",
    "WCL3-6",
    "WCL_2-5",
    "WCL_2-8",
    "WC1-6a",
    "WCL5-3",
    "WCL_2-12",
    "WCL2-11",
    "WCL_2-10",
    "HC8-6a"
}


# ============================================================
# CORRECTED CAUDATUM CLADE B
# Reference: caudatum_43c3d
# Total: 38 samples
# ============================================================

CAUDATUM_B = {

    # Seven isolates previously assigned to Clade A

    "NF4",
    "NF23",
    "SF_9",
    "NF_13",
    "SF_4",
    "NF_3",
    "NF_20",

    # Original Clade B isolates

    "SF_3",
    "caudatum_43c3d",
    "LP6-1",
    "C139",
    "LP6-10",
    "SF_5",
    "LP7-10",
    "6_II_4",
    "LP8-12",
    "LP7-14",
    "WL5-6B",
    "WL1-1C",
    "LP7-12",
    "LP6-3",
    "SF_6",
    "C082",
    "C171",
    "LP3-8",
    "LP7-5a",
    "LP7-3",
    "RL15-37",
    "RL15-61",
    "SC22-7",
    "SC22-28",
    "SC22-27",
    "SC22-22",
    "SC22-20",
    "SC22-16",
    "SC22-36",
    "caudatum_C083",

    # Newly confirmed Clade B isolate

    "WL5-7B"
}


# ============================================================
# EXCLUDED SAMPLES
# ============================================================

EXCLUDED = {
    "caudatum_C026",
    "C026",
    "SWL_1-29"
}


# ============================================================
# OPTIONAL C139 EXCLUSION
# ============================================================

if EXCLUDE_C139:

    CAUDATUM_B.discard("C139")

    EXCLUDED.add("C139")

    OUTPUT_BASE = OUTPUT_BASE / "without_C139"

else:

    OUTPUT_BASE = OUTPUT_BASE / "all_samples"


# ============================================================
# OUTPUT DIRECTORIES
# ============================================================

OUT_A = (
    OUTPUT_BASE /
    "caud_A" /
    "oriented_like_reference"
)

OUT_B = (
    OUTPUT_BASE /
    "caud_B" /
    "oriented_like_reference"
)


# ============================================================
# CLEAN SAMPLE NAMES
# ============================================================

def clean_sample_name(fasta_file):

    name = fasta_file.stem

    suffix = "__caudatum"

    if name.endswith(suffix):

        name = name[:-len(suffix)]

    return name


# ============================================================
# VALIDATE INPUT DIRECTORY
# ============================================================

if not INPUT_DIR.is_dir():

    raise FileNotFoundError(INPUT_DIR)


# ============================================================
# VALIDATE CLADE ASSIGNMENTS
# ============================================================

overlap = CAUDATUM_A & CAUDATUM_B

if overlap:

    raise ValueError(
        f"Overlapping clade assignments: {overlap}"
    )


excluded_overlap = (
    (CAUDATUM_A | CAUDATUM_B)
    & EXCLUDED
)

if excluded_overlap:

    raise ValueError(
        f"Excluded samples assigned to clades: "
        f"{excluded_overlap}"
    )


# ============================================================
# VALIDATE EXPECTED SAMPLE COUNTS
# ============================================================

expected_a = 27

expected_b = 37 if EXCLUDE_C139 else 38


if len(CAUDATUM_A) != expected_a:

    raise ValueError(
        f"Expected {expected_a} Clade A samples, "
        f"found {len(CAUDATUM_A)}"
    )


if len(CAUDATUM_B) != expected_b:

    raise ValueError(
        f"Expected {expected_b} Clade B samples, "
        f"found {len(CAUDATUM_B)}"
    )


# ============================================================
# CREATE OUTPUT DIRECTORIES
# ============================================================

OUT_A.mkdir(
    parents=True,
    exist_ok=True
)

OUT_B.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# PREVENT STALE FASTA FILES FROM EARLIER RUNS
# ============================================================

for folder, expected in [
    (OUT_A, CAUDATUM_A),
    (OUT_B, CAUDATUM_B)
]:

    unexpected = [

        f.name

        for f in folder.glob("*.fasta")

        if clean_sample_name(f) not in expected

    ]

    if unexpected:

        raise ValueError(

            f"Unexpected existing FASTAs in {folder}: "

            f"{unexpected}"
        )


# ============================================================
# INITIALIZE COUNTERS
# ============================================================

copied_a = set()

copied_b = set()

excluded_samples = set()

unassigned = set()

observed = set()


# ============================================================
# FIND INPUT FASTA FILES
# ============================================================

fasta_files = sorted(
    INPUT_DIR.glob("*.fasta")
)

if not fasta_files:

    raise ValueError(
        f"No FASTA files found in {INPUT_DIR}"
    )


# ============================================================
# PRINT CONFIGURATION
# ============================================================

print("=" * 100)

print("FINAL CORRECTED CAUDATUM CLADE ASSIGNMENTS")

print("=" * 100)

print("Input directory:", INPUT_DIR)

print("Output directory:", OUTPUT_BASE)

print("Expected Clade A:", expected_a)

print("Expected Clade B:", expected_b)

print("Expected total:", expected_a + expected_b)

print("Exclude C139:", EXCLUDE_C139)

print("=" * 100)


# ============================================================
# COPY FASTA FILES
# ============================================================

for fasta in fasta_files:

    sample = clean_sample_name(fasta)

    if sample in observed:

        raise ValueError(
            f"Duplicate sample: {sample}"
        )

    observed.add(sample)


    # ========================================================
    # EXCLUDED SAMPLES
    # ========================================================

    if sample in EXCLUDED:

        excluded_samples.add(sample)

        print(
            f"[EXCLUDED] {fasta.name}"
        )


    # ========================================================
    # CLADE A
    # ========================================================

    elif sample in CAUDATUM_A:

        shutil.copy2(

            fasta,

            OUT_A / fasta.name

        )

        copied_a.add(sample)

        print(
            f"[CLADE A] {fasta.name}"
        )


    # ========================================================
    # CLADE B
    # ========================================================

    elif sample in CAUDATUM_B:

        shutil.copy2(

            fasta,

            OUT_B / fasta.name

        )

        copied_b.add(sample)

        print(
            f"[CLADE B] {fasta.name}"
        )


    # ========================================================
    # UNASSIGNED SAMPLES
    # ========================================================

    else:

        unassigned.add(sample)

        print(
            f"[UNASSIGNED] {fasta.name}"
        )


# ============================================================
# IDENTIFY MISSING SAMPLES
# ============================================================

missing_a = CAUDATUM_A - copied_a

missing_b = CAUDATUM_B - copied_b


# ============================================================
# VERIFY OUTPUT FASTA MEMBERSHIP
# ============================================================

actual_a = {

    clean_sample_name(f)

    for f in OUT_A.glob("*.fasta")

}

actual_b = {

    clean_sample_name(f)

    for f in OUT_B.glob("*.fasta")

}


# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" + "=" * 100)

print("FINAL SUMMARY")

print("=" * 100)


print("Clade A reference : WCL_2-4")

print("Expected samples  :", expected_a)

print("Copied samples    :", len(copied_a))

print("Output FASTAs     :", len(actual_a))


print()


print("Clade B reference : caudatum_43c3d")

print("Expected samples  :", expected_b)

print("Copied samples    :", len(copied_b))

print("Output FASTAs     :", len(actual_b))


print()


print(
    "Total input FASTAs:",
    len(fasta_files)
)

print(
    "Total assigned    :",
    len(copied_a) + len(copied_b)
)

print(
    "Total excluded    :",
    len(excluded_samples)
)

print(
    "Excluded samples  :",
    sorted(excluded_samples)
)

print(
    "Unassigned samples:",
    sorted(unassigned)
)

print(
    "Missing Clade A   :",
    sorted(missing_a)
)

print(
    "Missing Clade B   :",
    sorted(missing_b)
)


print("\nOutput directories:")

print(OUT_A)

print(OUT_B)


# ============================================================
# SAVE SAMPLE ASSIGNMENTS
# ============================================================

assignment_file = (

    OUTPUT_BASE /

    "caudatum_final_clade_assignments.tsv"

)


with open(assignment_file, "w") as out:

    out.write(
        "Sample\tClade\tStatus\n"
    )

    for sample in sorted(copied_a):

        out.write(
            f"{sample}\tA\tincluded\n"
        )

    for sample in sorted(copied_b):

        out.write(
            f"{sample}\tB\tincluded\n"
        )

    for sample in sorted(excluded_samples):

        out.write(
            f"{sample}\tNA\texcluded\n"
        )

    for sample in sorted(unassigned):

        out.write(
            f"{sample}\tNA\tunassigned\n"
        )

    for sample in sorted(missing_a):

        out.write(
            f"{sample}\tA\tmissing\n"
        )

    for sample in sorted(missing_b):

        out.write(
            f"{sample}\tB\tmissing\n"
        )


print(
    "\nSample assignments:",
    assignment_file
)


# ============================================================
# FINAL VALIDATION
# ============================================================

if missing_a or missing_b or unassigned:

    raise SystemExit(

        "ERROR: Check missing or unassigned samples."

    )


if actual_a != CAUDATUM_A:

    raise SystemExit(

        "ERROR: Clade A output membership mismatch."

    )


if actual_b != CAUDATUM_B:

    raise SystemExit(

        "ERROR: Clade B output membership mismatch."

    )


if actual_a & actual_b:

    raise SystemExit(

        "ERROR: Overlapping samples in output directories."

    )


if len(actual_a) != expected_a:

    raise SystemExit(

        "ERROR: Incorrect Clade A sample count."

    )


if len(actual_b) != expected_b:

    raise SystemExit(

        "ERROR: Incorrect Clade B sample count."

    )


if (
    len(copied_a)
    + len(copied_b)
    + len(excluded_samples)
    + len(unassigned)
    != len(fasta_files)
):

    raise SystemExit(

        "ERROR: Input sample accounting mismatch."

    )


# ============================================================
# COMPLETE
# ============================================================

print("\n" + "=" * 100)

print("CLADE SPLITTING COMPLETE")

print("=" * 100)

print("Final Clade A samples:", len(actual_a))

print("Final Clade B samples:", len(actual_b))

print(
    "Final total included:",
    len(actual_a) + len(actual_b)
)

print("=" * 100)
