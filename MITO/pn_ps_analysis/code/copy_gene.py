#!/usr/bin/env python3

from pathlib import Path
import shutil

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/pn_ps_new"
)

SOURCE = BASE / "new_pnps_revision"
DESTINATION = BASE / "new_pnps_rev"

DESTINATION.mkdir(parents=True, exist_ok=True)

copied_dirs = 0
copied_files = 0

for species_dir in sorted(SOURCE.iterdir()):

    if not species_dir.is_dir():
        continue

    for folder in sorted(species_dir.iterdir()):

        if not folder.is_dir():
            continue

        if (
            folder.name == "gene_fasta"
            or folder.name.startswith("gene_fasta_clade_")
        ):

            destination = (
                DESTINATION /
                species_dir.name /
                folder.name
            )

            destination.mkdir(
                parents=True,
                exist_ok=True
            )

            n_files = 0

            # Copy all files and nested directories
            for src_file in sorted(folder.rglob("*")):

                if not src_file.is_file():
                    continue

                relative_path = src_file.relative_to(folder)

                dst_file = destination / relative_path

                dst_file.parent.mkdir(
                    parents=True,
                    exist_ok=True
                )

                shutil.copy2(
                    str(src_file),
                    str(dst_file)
                )

                n_files += 1

            print(
                "[COPIED] {}/{} | {} files".format(
                    species_dir.name,
                    folder.name,
                    n_files
                )
            )

            copied_dirs += 1
            copied_files += n_files

print("\n" + "=" * 80)
print("COPY COMPLETE")
print("Total directories copied:", copied_dirs)
print("Total files copied:", copied_files)
print("Destination:", DESTINATION)
print("=" * 80)
