import os
import argparse

def generate_chunk_intervals_bed(fai_file_path, chunk_size, output_bed_path):
    """
    Generates a BED file containing genomic intervals (chunks) of a fixed size.
    """
    if not os.path.exists(fai_file_path):
        raise FileNotFoundError(f"Error: .fai file not found at '{fai_file_path}'")

    if not isinstance(chunk_size, int) or chunk_size <= 0:
        raise ValueError("Error: chunk_size must be a positive integer.")

    print(f"Generating chunk interval BED file: {output_bed_path}...")

    try:
        with (
            open(fai_file_path, 'r') as fai_file,
            open(output_bed_path, 'w') as intervals_out
        ):
            for line in fai_file:
                parts = line.strip().split('\t')
                if len(parts) < 2:
                    continue

                chrom_name = parts[0]
                try:
                    chrom_length = int(parts[1])
                except ValueError:
                    continue

                # --- Generate Intervals ---
                # We start at 0 and move forward by chunk_size
                current_start = 0
                while current_start < chrom_length:
                    current_end = current_start + chunk_size

                    # If the chunk extends past the chromosome end,
                    # cap it at the actual chromosome length.
                    if current_end > chrom_length:
                        current_end = chrom_length

                    intervals_out.write(f"{chrom_name}\t{current_start}\t{current_end}\n")
                    current_start += chunk_size

        print("Interval BED file generated successfully!")

    except IOError as e:
        print(f"An I/O error occurred: {e}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate a BED file of genomic intervals (chunks) from a .fai index."
    )
    parser.add_argument("fai_file", type=str, help="Path to input .fai file.")
    parser.add_argument("chunk_size", type=int, help="Size of chunks in base pairs.")
    parser.add_argument("output_bed", type=str, help="Path for output BED file.")

    args = parser.parse_args()

    try:
        generate_chunk_intervals_bed(args.fai_file, args.chunk_size, args.output_bed)
    except Exception as e:
        print(f"Error: {e}")
