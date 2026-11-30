# Genomic-BLAST-Variant-ScreeningGenomic-BLAST-Variant-Screening/


import os
import csv
import argparse
from pathlib import Path
from datetime import datetime, timezone

from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW, NCBIXML


# ==========================================
# PROJECT: ROHIT KUMAR
# Genomic Homology & Variant Screening
# ==========================================

def configure_ncbi():
    email = os.getenv("NCBI_EMAIL")

    if not email:
        raise ValueError(
            "Please configure NCBI_EMAIL environment variable."
        )

    Entrez.email = email
    Entrez.tool = "RohitKumar_GenomicPipeline"

    api_key = os.getenv("NCBI_API_KEY")
    if api_key:
        Entrez.api_key = api_key


# ==========================================
# 1. FETCH BIOLOGICAL SEQUENCE
# ==========================================

def fetch_sequence(accession):

    databases = ["protein", "nuccore"]

    for database in databases:

        try:
            print(f"[INFO] Searching NCBI {database}...")

            with Entrez.efetch(
                db=database,
                id=accession,
                rettype="fasta",
                retmode="text"
            ) as handle:

                record = SeqIO.read(handle, "fasta")

            if len(record.seq) > 0:
                print("[SUCCESS] Sequence retrieved.")
                return record, database

        except Exception as error:
            print(f"[WARNING] {database}: {error}")

    raise RuntimeError(
        f"Unable to retrieve accession: {accession}"
    )


# ==========================================
# 2. SAVE FASTA
# ==========================================

def save_fasta(record, output_dir):

    path = output_dir / "query_sequence.fasta"

    SeqIO.write(record, path, "fasta")

    print(f"[SUCCESS] FASTA saved: {path}")

    return path


# ==========================================
# 3. AUTOMATED NCBI BLAST
# ==========================================

def run_blast(record, database, output_dir,
              evalue=1e-5, max_hits=100):

    sequence_type = (
        "blastp" if database == "protein" else "blastn"
    )

    blast_database = (
        "swissprot" if sequence_type == "blastp" else "nt"
    )

    print(f"[INFO] Running {sequence_type}")
    print(f"[INFO] Database: {blast_database}")
    print("[INFO] Waiting for NCBI BLAST results...")

    result = NCBIWWW.qblast(
        program=sequence_type,
        database=blast_database,
        sequence=str(record.seq),
        expect=evalue,
        hitlist_size=max_hits,
        format_type="XML"
    )

    xml_path = output_dir / "blast_results.xml"

    try:
        with open(xml_path, "wb") as file:
            while True:
                chunk = result.read(1024 * 1024)
                if not chunk:
                    break
                file.write(chunk)
    finally:
        result.close()

    print("[SUCCESS] BLAST results downloaded.")

    return xml_path, sequence_type, blast_database


# ==========================================
# 4. PARSE BLAST XML
# ==========================================

def analyze_blast(xml_path, query_length):

    results = []

    with open(xml_path, "r", encoding="utf-8") as file:

        for record in NCBIXML.parse(file):

            for alignment in record.alignments:

                for hsp in alignment.hsps:

                    length = hsp.align_length

                    if length == 0:
                        continue

                    identity = (
                        hsp.identities / length
                    ) * 100

                    similarity = (
                        hsp.positives / length
                    ) * 100

                    coverage = (
                        (hsp.query_end - hsp.query_start + 1)
                        / query_length
                    ) * 100

                    results.append({

                        "accession": alignment.accession,

                        "description": alignment.hit_def,

                        "evalue": hsp.expect,

                        "bit_score": hsp.bits,

                        "alignment_length": length,

                        "identity_percent": round(
                            identity, 2
                        ),

                        "similarity_percent": round(
                            similarity, 2
                        ),

                        "query_coverage": round(
                            coverage, 2
                        ),

                        "gaps": hsp.gaps

                    })

    return results


# ==========================================
# 5. FILTER HOMOLOGOUS SEQUENCES
# ==========================================

def filter_homologs(results,
                    evalue_threshold=1e-5,
                    identity_threshold=60):

    filtered = []

    for hit in results:

        if (
            hit["evalue"] < evalue_threshold
            and hit["identity_percent"] > identity_threshold
        ):

            filtered.append(hit)

    print(
        f"[INFO] Total alignments: {len(results)}"
    )

    print(
        f"[INFO] Filtered homologs: {len(filtered)}"
    )

    return filtered


# ==========================================
# 6. SNP SCREENING
# ==========================================

def screen_variants(sequence, variant_file):

    results = []

    if not variant_file:
        return results

    if not variant_file.exists():
        raise FileNotFoundError(variant_file)

    sequence = str(sequence).upper()

    with open(
        variant_file,
        "r",
        newline="",
        encoding="utf-8-sig"
    ) as file:

        reader = csv.DictReader(file)

        required = {
            "rsid",
            "position_1based",
            "reference",
            "alternate"
        }

        if not required.issubset(reader.fieldnames or []):
            raise ValueError(
                "Variant CSV must contain: "
                "rsid, position_1based, reference, alternate"
            )

        for row in reader:

            position = int(row["position_1based"])

            reference = row["reference"].upper()
            alternate = row["alternate"].upper()

            if not 1 <= position <= len(sequence):
                observed = "OUT_OF_RANGE"
                status = "INVALID_POSITION"

            else:
                observed = sequence[position - 1]

                if observed == reference:
                    status = "QUERY_MATCHES_REFERENCE"

                elif observed == alternate:
                    status = "QUERY_MATCHES_ALTERNATE"

                else:
                    status = "OTHER_ALLELE"

            results.append({

                "rsid": row["rsid"],

                "position": position,

                "reference": reference,

                "alternate": alternate,

                "observed": observed,

                "status": status

            })

    return results


# ==========================================
# 7. EXPORT CSV REPORT
# ==========================================

def export_csv(results, path):

    if not results:
        print("[INFO] No results to export.")
        return

    with open(
        path,
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(results[0].keys())
        )

        writer.writeheader()
        writer.writerows(results)

    print(f"[SUCCESS] CSV generated: {path}")


# ==========================================
# 8. GENERATE MARKDOWN REPORT
# ==========================================

def generate_report(
    accession,
    sequence,
    all_hits,
    filtered_hits,
    variants,
    output_dir
):

    path = output_dir / "analysis_report.md"

    lines = [

        "# Genomic Sequence Analysis Report",

        "",
        "**Author:** Rohit Kumar",

        f"**Accession:** {accession}",

        f"**Sequence Length:** {len(sequence)}",

        f"**Analysis Date (UTC):** "
        f"{datetime.now(timezone.utc).isoformat()}",

        "",
        "## BLAST Analysis",

        f"- Total alignments: {len(all_hits)}",

        f"- Filtered homologs: {len(filtered_hits)}",

        "",
        "## Homologous Sequence Matches",

        "| Accession | Identity | Similarity | E-value | Coverage |",

        "|---|---:|---:|---:|---:|"

    ]

    for hit in filtered_hits:

        lines.append(

            f"| {hit['accession']} "
            f"| {hit['identity_percent']}% "
            f"| {hit['similarity_percent']}% "
            f"| {hit['evalue']:.3g} "
            f"| {hit['query_coverage']}% |"

        )

    lines.extend([

        "",
        "## Curated Variant Screening",

        "| rsID | Position | Reference | Alternate | Observed | Status |",

        "|---|---:|---|---|---|---|"

    ])

    for variant in variants:

        lines.append(

            f"| {variant['rsid']} "
            f"| {variant['position']} "
            f"| {variant['reference']} "
            f"| {variant['alternate']} "
            f"| {variant['observed']} "
            f"| {variant['status']} |"

        )

    lines.extend([

        "",
        "## Scientific Limitations",

        "BLAST similarity does not establish pathogenicity.",

        "Variant screening uses a supplied CSV and exact query-sequence positions.",

        "This workflow is not a clinical diagnostic system."

    ])

    path.write_text(
        "\n".join(lines),
        encoding="utf-8"
    )

    print(f"[SUCCESS] Report generated: {path}")


# ==========================================
# 9. MAIN PIPELINE
# ==========================================

def main():

    parser = argparse.ArgumentParser(
        description="Automated Genomic BLAST Pipeline"
    )

    parser.add_argument(
        "--accession",
        required=True
    )

    parser.add_argument(
        "--variants",
        default=None
    )

    parser.add_argument(
        "--output",
        default="reports"
    )

    parser.add_argument(
        "--evalue",
        type=float,
        default=1e-5
    )

    parser.add_argument(
        "--identity",
        type=float,
        default=60
    )

    args = parser.parse_args()

    output_dir = Path(args.output)
    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    configure_ncbi()

    # Fetch sequence
    record, database = fetch_sequence(
        args.accession
    )

    save_fasta(record, output_dir)

    # Run BLAST
    xml_path, program, blast_database = run_blast(
        record,
        database,
        output_dir,
        args.evalue
    )

    # Analyze alignments
    all_hits = analyze_blast(
        xml_path,
        len(record.seq)
    )

    # Filter results
    filtered_hits = filter_homologs(
        all_hits,
        args.evalue,
        args.identity
    )

    # Export results
    export_csv(
        all_hits,
        output_dir / "homology_results.csv"
    )

    export_csv(
        filtered_hits,
        output_dir / "filtered_homologs.csv"
    )

    # SNP screening
    variant_file = (
        Path(args.variants)
        if args.variants else None
    )

    variants = screen_variants(
        record.seq,
        variant_file
    )

    export_csv(
        variants,
        output_dir / "variant_results.csv"
    )

    # Final report
    generate_report(
        args.accession,
        record.seq,
        all_hits,
        filtered_hits,
        variants,
        output_dir
    )

    print("\n================================")
    print("PIPELINE EXECUTION COMPLETED")
    print("Developed by Rohit Kumar")
    print("================================")


if __name__ == "__main__":

    main()

















│
├── README.md
├── PROJECT_BRIEF.md
├── requirements.txt
├── .env.example
│
├── src/
│   └── pipeline.py
│
├── data/
│   └── known_variants_template.csv
│
├── reports/
│
└── screenshots/
