import argparse
import sys
import os
import heapq
import re
import pandas as pd
import csv
import tempfile
import shutil

def chromosome_sort_key(chrom):
    """Custom sort key for chromosomes (chr1, chr2, ..., chrX, chrY)."""
    match = re.match(r'chr(\d+|X|Y)', chrom)
    if match:
        part = match.group(1)
        if part.isdigit():
            return int(part)
        elif part == 'X':
            return 1000
        elif part == 'Y':
            return 1001
    elif chrom.startswith("chr"):
        return 2000 + ord(chrom[3]) if len(chrom) > 3 else 2000
    return chrom

def parse_region_key(line, region_idx, filename):
    """Parses a line to extract (chrom_key, start_int) from the 'Region' column."""
    fields = line.strip().split('\t')
    try:
        region_str = fields[region_idx]
        chrom_part, pos_part = region_str.split(':')
        start_str = pos_part.split('-')[0]
        return (chromosome_sort_key(chrom_part), int(start_str))
    except (ValueError, IndexError, KeyError) as e:
        return None

def is_sorted_by_region(input_file):
    """Checks if the file is already sorted by Region."""
    try:
        with open(input_file, 'r', newline='') as f:
            reader = csv.reader(f, delimiter='\t')
            header = next(reader)
            if "Region" not in header: return False
            reg_idx = header.index("Region")
            last_key = None
            for row in reader:
                current_key = parse_region_key('\t'.join(row), reg_idx, input_file)
                if last_key and current_key < last_key: return False
                last_key = current_key
        return True
    except: return False

def sort_chunk(chunk, temp_index, temp_dir):
    """Sorts a chunk and saves to a temp file."""
    extracted = chunk['Region'].str.extract(r'(?P<chrom>[^:]+):(?P<start>\d+)-')
    chunk['temp_chrom_key'] = extracted['chrom'].apply(chromosome_sort_key)
    chunk['temp_start'] = extracted['start'].astype(int)
    chunk = chunk.sort_values(by=['temp_chrom_key', 'temp_start']).drop(columns=['temp_chrom_key', 'temp_start'])
    temp_file = os.path.join(temp_dir, f"temp_sorted_chunk_{temp_index}.tsv")
    chunk.to_csv(temp_file, sep='\t', index=False, header=False)
    return temp_file

def sort_large_tsv_by_region(input_file, output_file, chunk_size, temp_dir_base=None):
    """Sorts a single file by Region logic."""
    if is_sorted_by_region(input_file):
        with open(input_file, 'r') as f_in, open(output_file, 'w') as f_out:
            next(f_in) # Skip header
            shutil.copyfileobj(f_in, f_out)
        return True
    temp_dir = tempfile.mkdtemp(prefix="region_sort_", dir=temp_dir_base)
    temp_files = []
    try:
        header = pd.read_csv(input_file, sep='\t', nrows=0).columns.tolist()
        reg_idx = header.index("Region")
        for i, chunk in enumerate(pd.read_csv(input_file, sep='\t', chunksize=chunk_size)):
            temp_files.append(sort_chunk(chunk, i, temp_dir))
        merge_sorted_chunks(temp_files, output_file, None, reg_idx)
        return True
    finally: shutil.rmtree(temp_dir)

def merge_sorted_chunks(temp_files, output_file, header, reg_idx):
    """Performs the k-way merge using a heap."""
    open_files = [open(f, 'r') for f in temp_files]
    readers = [csv.reader(f, delimiter='\t') for f in open_files]
    heap = []
    with open(output_file, 'w', newline='') as out_f:
        writer = csv.writer(out_f, delimiter='\t')
        if header: writer.writerow(header)
        for i, r in enumerate(readers):
            try:
                row = next(r)
                key = parse_region_key('\t'.join(row), reg_idx, temp_files[i])
                heapq.heappush(heap, (key, row, i))
            except StopIteration: pass
        while heap:
            val, row, idx = heapq.heappop(heap)
            writer.writerow(row)
            try:
                next_row = next(readers[idx])
                next_key = parse_region_key('\t'.join(next_row), reg_idx, temp_files[idx])
                heapq.heappush(heap, (next_key, next_row, idx))
            except StopIteration: pass
    for f in open_files: f.close()

def main_merge(input_paths, output_file, chunk_size):
    """Modified to handle file lists or direct file arguments."""
    actual_files = []
    for path in input_paths:
        if path.endswith('.txt'):
            with open(path, 'r') as f:
                for line in f:
                    clean_line = line.strip()
                    if clean_line and os.path.exists(clean_line):
                        actual_files.append(clean_line)
        else:
            if os.path.exists(path):
                actual_files.append(path)

    if not actual_files:
        print("Error: No valid input files found.")
        return

    main_temp_dir = tempfile.mkdtemp(prefix="multi_merge_")
    sorted_intermediates = []
    try:
        expected_header = None
        for i, infile in enumerate(actual_files):
            print(f"[{i+1}/{len(actual_files)}] Sorting {infile}...")
            h = pd.read_csv(infile, sep='\t', nrows=0).columns.tolist()
            if i == 0:
                expected_header, reg_idx = h, h.index("Region")
            elif h != expected_header:
                print(f"Warning: Header mismatch in {infile}. Skipping.")
                continue
            temp_out = os.path.join(main_temp_dir, f"sorted_{i}.tsv")
            sort_large_tsv_by_region(infile, temp_out, chunk_size, main_temp_dir)
            sorted_intermediates.append(temp_out)

        print("Merging all sorted files...")
        merge_sorted_chunks(sorted_intermediates, output_file, expected_header, reg_idx)
        print(f"Success! Saved to {output_file}")
    finally: shutil.rmtree(main_temp_dir)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge TSVs by 'Region'")
    parser.add_argument('inputs', nargs='+', help='TSV files or a .txt file containing a list of TSV paths.')
    parser.add_argument('-o', '--output', required=True)
    parser.add_argument('-c', '--chunk_size', type=int, default=100000)
    args = parser.parse_args()
    main_merge(args.inputs, args.output, args.chunk_size)
