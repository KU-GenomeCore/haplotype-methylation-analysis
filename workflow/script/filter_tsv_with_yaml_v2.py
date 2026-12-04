import pandas as pd
import yaml
import argparse
import sys
import os

def main():
    parser = argparse.ArgumentParser(description="Filter merged Region TSV using YAML logic.")
    parser.add_argument("input", help="Input merged TSV file")
    parser.add_argument("output", help="Output filtered TSV file")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--condition", help="String condition, e.g., '(N_All > 10)'")
    group.add_argument("--config", help="Path to YAML config")
    parser.add_argument("-c", "--chunk_size", type=int, default=100000, help="Chunk size for processing")

    args = parser.parse_args()
    config_data = {}

    # 1. Parse Configuration
    if args.config:
        try:
            with open(args.config, 'r') as f:
                config_data = yaml.safe_load(f)
                condition = config_data.get('filter_condition', "")
                string_filters = config_data.get('string_filters', [])
        except Exception as e:
            print(f"Error reading YAML: {e}", file=sys.stderr); sys.exit(1)
    else:
        condition = args.condition
        string_filters = []

    # 2. Process in Chunks
    print(f"Filtering {args.input}...")
    first_chunk = True
    total_kept = 0
    total_initial = 0

    try:
        # Use a reader to process the file piece by piece
        reader = pd.read_csv(args.input, sep='\t', chunksize=args.chunk_size,
                             low_memory=False, keep_default_na=False)

        for chunk in reader:
            initial_chunk_len = len(chunk)
            total_initial += initial_chunk_len

            # 3. Apply String Filters (e.g., matching 'chr2' in Region)
            for sf in string_filters:
                col = sf.get('column')
                pattern = sf.get('match')
                action = sf.get('action', 'include')

                if col in chunk.columns:
                    contains_mask = chunk[col].astype(str).str.contains(pattern, na=False)
                    if action == 'exclude':
                        chunk = chunk[~contains_mask]
                    else:
                        chunk = chunk[contains_mask]

            # 4. Apply Numeric Condition (e.g., Log2FC > 0.5)
            if condition and not chunk.empty:
                # Create a numeric-safe copy for eval
                # Note: 'Region' will be coerced to NaN here, which is fine
                chunk_numeric = chunk.apply(pd.to_numeric, errors='coerce')
                try:
                    mask = chunk_numeric.eval(condition, engine='python')
                    mask = mask.fillna(False).astype(bool)
                    chunk = chunk[mask]
                except Exception as e:
                    print(f"Error in numeric evaluation: {e}", file=sys.stderr); sys.exit(1)

            # 5. Write to Output
            if not chunk.empty:
                total_kept += len(chunk)
                # Write header only for the first chunk
                chunk.to_csv(args.output, sep='\t', index=False, mode='a' if not first_chunk else 'w',
                             header=first_chunk)
                first_chunk = False

        print(f"Filtering Complete.")
        print(f"Total rows processed: {total_initial}")
        print(f"Total rows kept:      {total_kept}")

    except Exception as e:
        print(f"An error occurred: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()
