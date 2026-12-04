import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
import argparse
import numpy as np
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description="Generate histograms with adaptive range limiting.")
    parser.add_argument("input", help="Path to the TSV file")
    parser.add_argument("-o", "--output_dir", default="histograms", help="Directory to save plots")
    args = parser.parse_args()

    # 1. Load data
    print(f"Reading {args.input}...")
    try:
        df = pd.read_csv(args.input, sep='\t', low_memory=False)
    except Exception as e:
        print(f"Error reading file: {e}")
        return

    # 2. Setup output directory
    if not os.path.exists(args.output_dir):
        os.makedirs(args.output_dir)

    # 3. Filter for numeric columns
    numeric_cols = df.select_dtypes(include=['number']).columns.tolist()

    if not numeric_cols:
        print("No numeric columns found to plot.")
        return

    print(f"Generating histograms for {len(numeric_cols)} columns...")

    # 4. Plotting Loop
    sns.set_style("whitegrid")
    for col in numeric_cols:
        # Drop NAs and convert to numeric
        data_series = pd.to_numeric(df[col], errors='coerce').dropna()

        if data_series.empty:
            continue

        # --- Calculate Dynamic Limits ---
        d_min = data_series.min()
        d_max = data_series.max()

        # Check if the data is a ratio (strictly between 0 and 1)
        if d_min >= 0 and d_max <= 1:
            xmin, xmax = 0.0, 1.0
            range_type = "Ratio [0, 1]"
        else:
            # Fallback to 5*median logic
            abs_median = np.median(np.abs(data_series))
            limit = 5 * abs_median

            # Start at 0 if no negative values, else -limit
            xmin = -limit if d_min < 0 else 0
            xmax = limit
            range_type = f"5x Median ({xmin:.2f} to {xmax:.2f})"

        # Safety check: if median was 0 and xmax is 0, provide a default view
        if xmax <= xmin:
            xmax = xmin + 1

        # --- Create Plot ---
        plt.figure(figsize=(8, 6))

        # Filter data to the chosen window for better bin calculation
        plot_filter = (data_series >= xmin) & (data_series <= xmax)
        sns.histplot(data_series[plot_filter], kde=True, color="skyblue")

        plt.xlim(xmin, xmax)
        plt.title(f'Distribution of {col}\nScale: {range_type}')
        plt.xlabel(col)
        plt.ylabel('Frequency')

        # Save plot
        safe_name = col.replace('/', '_').replace(' ', '_').replace('-', '_')
        output_path = os.path.join(args.output_dir, f"{safe_name}_hist.png")
        plt.savefig(output_path)
        plt.close()
        print(f"Saved: {output_path}")

    # --- 5. Create Flag File ---
    done_file = os.path.join(args.output_dir, "histogram.done")
    with open(done_file, 'w') as f:
        f.write("Success") # You can also write a timestamp here

    print(f"\nAll plots saved to '{args.output_dir}'")
    print(f"Status file created: {done_file}")

if __name__ == "__main__":
    main()
