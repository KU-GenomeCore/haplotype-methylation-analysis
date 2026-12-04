import argparse
import sys

def generate_chrom_bed(fai_path, output_path):
    try:
        with open(fai_path, 'r') as fai, open(output_path, 'w') as bed:
            for line in fai:
                # FAI format: Name, Length, Offset, LineLength, BinaryLineLength
                fields = line.strip().split('\t')
                if len(fields) < 2:
                    continue

                chrom = fields[0]
                length = fields[1]

                # BED format: chrom, start (0-based), end, name
                # Added "chromosome" as the 4th column
                bed.write(f"{chrom}\t0\t{length}\tchromosome\n")

        print(f"Successfully created: {output_path}")

    except FileNotFoundError:
        print(f"Error: The file '{fai_path}' was not found.")
    except Exception as e:
        print(f"An error occurred: {e}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Convert a FASTA .fai index to a whole-chromosome BED file.")
    parser.add_argument("fai", help="Path to the input .fai file")
    parser.add_argument("-o", "--output", default="genome_regions.bed", help="Output BED filename (default: genome_regions.bed)")

    args = parser.parse_args()
    generate_chrom_bed(args.fai, args.output)
