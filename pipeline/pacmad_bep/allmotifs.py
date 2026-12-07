#!/usr/bin/env python3

import os
import glob
import re
import csv
from collections import Counter, defaultdict


# ============================================================
# CONFIG
# ============================================================

OUTPUT = "allmotifs.csv"
OCCURRENCE_OUTPUT = "motif_occurrence.csv"


# The six C4 species
C4_SPECIES = {
    "GRMZM": "GRMZM",
    "Pahal": "Pahal",
    "Sevir": "Sevir",
    "Urofu": "Urofu",
    "ELECO": "ELECO",
    "Pavag": "Pavag"
}

# The eight PACMAD species (six C4 + the two C3 PACMAD species)
PACMAD_SPECIES = dict(C4_SPECIES, Chala="Chala", OEL="OEL")


# ============================================================
# Identify species from sequence ID
# ============================================================

def get_species(seq_id):
    for prefix, species in PACMAD_SPECIES.items():
        if seq_id.startswith(prefix):
            return species
    return None


# ============================================================
# Parse one MEME text file
# ============================================================

def parse_meme_txt(meme_file, orthogroup):

    motif_rows = []
    occurrence_rows = []

    with open(meme_file, "r") as f:
        lines = f.readlines()

    # --------------------------------------------------------
    # Find every MOTIF header
    # --------------------------------------------------------

    motif_positions = []

    for i, line in enumerate(lines):

        m = re.match(
            r"^\s*MOTIF\s+(\S+)\s+(MEME-\d+)\s+"
            r"width\s*=\s*(\d+)\s+"
            r"sites\s*=\s*(\d+)\s+"
            r"llr\s*=\s*([0-9.eE+-]+)\s+"
            r"E-value\s*=\s*([0-9.eE+-]+)",
            line
        )

        if m:
            consensus = m.group(1)
            motif_id = m.group(2)
            width = int(m.group(3))
            sites = int(m.group(4))
            e_value = m.group(6)

            motif_positions.append(
                (
                    i,
                    motif_id,
                    consensus,
                    width,
                    sites,
                    e_value
                )
            )

    # --------------------------------------------------------
    # Process each motif
    # --------------------------------------------------------

    for index, motif_info in enumerate(motif_positions):

        start_line = motif_info[0]
        motif_id = motif_info[1]
        consensus = motif_info[2]
        width = motif_info[3]
        meme_sites = motif_info[4]
        e_value = motif_info[5]

        if index + 1 < len(motif_positions):
            end_line = motif_positions[index + 1][0]
        else:
            end_line = len(lines)

        # ----------------------------------------------------
        # Find site table
        # ----------------------------------------------------

        site_start = None

        for j in range(start_line, end_line):
            if "sites sorted by position p-value" in lines[j]:
                site_start = j
                break

        # Every individual hit is retained here.
        hits = []

        if site_start is not None:

            data_start = None

            for j in range(site_start, end_line):
                if re.match(
                    r"^\s*Sequence name\s+Strand\s+Start",
                    lines[j]
                ):
                    data_start = j + 2
                    break

            if data_start is not None:

                for j in range(data_start, end_line):

                    line = lines[j].rstrip("\n")

                    if line.startswith("-"):
                        break

                    if not line.strip():
                        continue

                    parts = line.split()

                    if len(parts) >= 5:

                        seq_id = parts[0]
                        strand = parts[1]

                        if strand not in ("+", "-"):
                            continue

                        start = parts[2]
                        p_value = parts[3]
                        site = parts[4]

                        hits.append({
                            "Sequence": seq_id,
                            "Strand": strand,
                            "Start": start,
                            "p_value": p_value,
                            "Site": site
                        })

        # ----------------------------------------------------
        # Count motif occurrences PER SEQUENCE
        # ----------------------------------------------------

        counts = Counter(hit["Sequence"] for hit in hits)

        # Unique sequences are used for ancestry/species presence.
        sequence_ids = list(counts.keys())

        # ----------------------------------------------------
        # Create occurrence-level rows
        # ----------------------------------------------------

        occurrence_number = defaultdict(int)

        for hit in hits:

            seq_id = hit["Sequence"]
            occurrence_number[seq_id] += 1
            count = counts[seq_id]

            occurrence_rows.append({
                "Orthogroup": orthogroup,
                "Motif_ID": motif_id,
                "Sequence": seq_id,
                "Strand": hit["Strand"],
                "Start": hit["Start"],
                "p_value": hit["p_value"],
                "Site": hit["Site"],
                "Occurrence_Number": occurrence_number[seq_id],
                "Total_Occurrences_In_Sequence": count,
                "Occurrence_Class": (
                    "Multiple" if count > 1 else "Single"
                )
            })

        # ----------------------------------------------------
        # Determine species present
        # ----------------------------------------------------

        species_present = set()

        for seq_id in sequence_ids:

            species = get_species(seq_id)

            if species:
                species_present.add(species)

        GRMZM_present = "GRMZM" in species_present
        Pahal_present = "Pahal" in species_present
        Sevir_present = "Sevir" in species_present
        Urofu_present = "Urofu" in species_present
        ELECO_present = "ELECO" in species_present
        Pavag_present = "Pavag" in species_present
        Chala_present = "Chala" in species_present
        OEL_present = "OEL" in species_present

        # Counts PACMAD species (0-8)
        species_count = len(species_present)

        all_c4 = (
            GRMZM_present and
            Pahal_present and
            Sevir_present and
            Urofu_present and
            ELECO_present and
            Pavag_present
        )

        all_pacmad = all_c4 and Chala_present and OEL_present

        # Number of sequences in which this motif occurs multiple times.
        multiple_sequence_count = sum(
            1 for n in counts.values() if n > 1
        )

        # Maximum number of occurrences in any one sequence.
        max_occurrences = max(counts.values(), default=0)

        # Total number of individual sites.
        total_sites = len(hits)

        # ----------------------------------------------------
        # Add one motif-level row
        # ----------------------------------------------------

        motif_rows.append({

            "Orthogroup": orthogroup,
            "Motif_ID": motif_id,
            "Consensus_Sequence": consensus,
            "E_value": e_value,
            "Width": width,
            "MEME_Sites": meme_sites,

            "All_C4_Species_Present": all_c4,
            "All_PACMAD_Species_Present": all_pacmad,
            "Species_Count": species_count,

            # Number of unique sequences containing the motif.
            "Total_Sequences": len(sequence_ids),

            # Number of individual motif hits across all sequences.
            "Total_Sites": total_sites,

            # Number of sequences where the motif occurs >1 time.
            "Sequences_With_Multiple_Occurrences": multiple_sequence_count,

            # Largest number of motif hits in a single sequence.
            "Max_Occurrences_In_Sequence": max_occurrences,

            "GRMZM_present": GRMZM_present,
            "Pahal_present": Pahal_present,
            "Sevir_present": Sevir_present,
            "Urofu_present": Urofu_present,
            "ELECO_present": ELECO_present,
            "Pavag_present": Pavag_present,
            "Chala_present": Chala_present,
            "OEL_present": OEL_present,

            "Sequence_IDs": "; ".join(sequence_ids)

        })

    return motif_rows, occurrence_rows


# ============================================================
# MAIN
# ============================================================

all_rows = []
all_occurrence_rows = []

og_dirs = sorted(glob.glob("*_OG"))

print(f"Found {len(og_dirs)} orthogroup directories")

for og_dir in og_dirs:

    orthogroup = og_dir

    meme_file = os.path.join(
        og_dir,
        f"{og_dir}_xst_out",
        "meme_out",
        "meme.txt"
    )

    if not os.path.exists(meme_file):
        print(f"SKIP {orthogroup}: meme.txt not found")
        continue

    print(f"Processing {orthogroup}")

    try:

        rows, occurrence_rows = parse_meme_txt(
            meme_file,
            orthogroup
        )

        all_rows.extend(rows)
        all_occurrence_rows.extend(occurrence_rows)

        print(
            f"    motifs found: {len(rows)}"
        )

        print(
            f"    individual motif sites: "
            f"{len(occurrence_rows)}"
        )

    except Exception as e:

        print(
            f"    ERROR: {e}"
        )


# ============================================================
# WRITE MOTIF-LEVEL CSV
# ============================================================

columns = [
    "Orthogroup",
    "Motif_ID",
    "Consensus_Sequence",
    "E_value",
    "Width",
    "MEME_Sites",
    "All_C4_Species_Present",
    "All_PACMAD_Species_Present",
    "Species_Count",
    "Total_Sequences",
    "Total_Sites",
    "Sequences_With_Multiple_Occurrences",
    "Max_Occurrences_In_Sequence",
    "GRMZM_present",
    "Pahal_present",
    "Sevir_present",
    "Urofu_present",
    "ELECO_present",
    "Pavag_present",
    "Chala_present",
    "OEL_present",
    "Sequence_IDs"
]

with open(OUTPUT, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=columns
    )

    writer.writeheader()
    writer.writerows(all_rows)


# ============================================================
# WRITE OCCURRENCE-LEVEL CSV
# ============================================================

occurrence_columns = [
    "Orthogroup",
    "Motif_ID",
    "Sequence",
    "Strand",
    "Start",
    "p_value",
    "Site",
    "Occurrence_Number",
    "Total_Occurrences_In_Sequence",
    "Occurrence_Class"
]

with open(OCCURRENCE_OUTPUT, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=occurrence_columns
    )

    writer.writeheader()
    writer.writerows(all_occurrence_rows)


# ============================================================
# SUMMARY
# ============================================================

print()
print("======================================")
print("Finished")
print("======================================")
print(f"Orthogroups found : {len(og_dirs)}")
print(f"Total motifs      : {len(all_rows)}")
print(f"Total motif sites : {len(all_occurrence_rows)}")
print(f"Motif-level output: {OUTPUT}")
print(f"Occurrence output : {OCCURRENCE_OUTPUT}")

