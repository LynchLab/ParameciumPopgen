#!/usr/bin/env python3

import os

import re



# Work from the current directory (contains atp9/, cob/, cox1/, ...).

base_dir = "."



for gene_folder in os.listdir(base_dir):

    gene_path = os.path.join(base_dir, gene_folder)

    if not os.path.isdir(gene_path) or gene_folder.startswith("."):

        continue



    # rst inside each gene folder (fallback to rst1)

    rst_path = os.path.join(gene_path, "rst")

    if not os.path.isfile(rst_path):

        rst1 = os.path.join(gene_path, "rst1")

        if os.path.isfile(rst1):

            rst_path = rst1

        else:

            continue



    temp_txt = os.path.join(gene_path, "all_sequences_after_second_marker.txt")

    output_fasta = os.path.join(gene_path, "all_sequences_cleaned_with_gaps.fasta")



    # === Step 1: Extract content after the 2nd occurrence of marker ===

    marker = "List of extant and reconstructed sequences"

    marker_count = 0

    collect = False

    with open(rst_path, "r") as infile, open(temp_txt, "w") as outfile:

        for line in infile:

            if marker in line:

                marker_count += 1

                if marker_count == 2:

                    collect = True

                continue

            if collect:

                outfile.write(line)



    # === Step 2: Clean and convert to FASTA (with gaps) ===

    with open(temp_txt, "r") as f:

        lines = f.readlines()



    # Skip size header line like "34 411" if present

    if lines:

        first = lines[0].strip()

        if re.match(r"^\d+\s+\d+$", first):

            lines = lines[1:]



    sequences = {}

    current_id = None

    current_seq_lines = []



    for line in lines:

        line = line.rstrip("\n")

        header_match = re.match(r"^(\S+)", line.strip())

        if header_match:

            id_candidate = header_match.group(1)

            if id_candidate.lower().startswith("node"):

                m = re.search(r'#(\d+)', line)

                if m:

                    node_label = f"node_{m.group(1)}"

                    if current_id:

                        sequences[current_id] = ''.join(current_seq_lines).replace(" ", "")

                    current_id = node_label

                    current_seq_lines = [line.split(m.group(0))[-1].strip()]

            else:

                if current_id:

                    sequences[current_id] = ''.join(current_seq_lines).replace(" ", "")

                current_id = id_candidate

                current_seq_lines = [line[len(id_candidate):].strip()]

        else:

            current_seq_lines.append(line.strip())



    if current_id:

        sequences[current_id] = ''.join(current_seq_lines).replace(" ", "")



    # === Write to FASTA ===

    with open(output_fasta, "w") as f_out:

        for seq_id, seq in sequences.items():

            f_out.write(f">{seq_id}\n")

            for i in range(0, len(seq), 70):

                f_out.write(seq[i:i+70] + "\n")



    print(f"✅ Processed: {gene_folder}")


