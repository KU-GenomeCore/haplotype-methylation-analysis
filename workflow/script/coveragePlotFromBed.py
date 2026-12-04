import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import sys
import os

def load_data(input_file, columns):
    """Helper to load specific columns and handle errors."""
    try:
        df = pd.read_csv(input_file, sep='\t', header=None, usecols=columns)
        return df
    except FileNotFoundError:
        print(f"Error: Input file not found at {input_file}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error reading input file: {e}", file=sys.stderr)
        sys.exit(1)

def plot_histogram(input_file, output_file, column_index):
    """Plots a histogram with mean and median lines."""
    df = load_data(input_file, [column_index])
    data_values = pd.to_numeric(df[column_index], errors='coerce').dropna()

    if data_values.empty:
        print(f"Error: No numeric data in column {column_index + 1}.")
        return

    mean_val, median_val = data_values.mean(), data_values.median()
    max_x = max(5 * mean_val, 20)

    plt.figure(figsize=(10, 6))
    plt.hist(data_values, bins=50, color='skyblue', edgecolor='black', range=(0, max_x))
    plt.axvline(mean_val, color='red', linestyle='--', label=f'Mean: {mean_val:.2f}')
    plt.axvline(median_val, color='green', linestyle='--', label=f'Median: {median_val:.2f}')

    plt.title(f'Histogram: {os.path.basename(input_file)} (Col {column_index + 1})')
    plt.xlabel(f"Column {column_index + 1} Values")
    plt.ylabel('Frequency')
    plt.legend()
    plt.savefig(output_file)
    plt.close()
    print(f"Histogram saved to {output_file}")

def plot_violin_panel(input_file, output_file, column_index):
    """Plots a panel of violin plots arrayed by chromosome."""
    # Column 0 is usually Chromosome in BED files
    df = load_data(input_file, [0, column_index])
    df.columns = ['chrom', 'value']
    df['value'] = pd.to_numeric(df['value'], errors='coerce')
    df = df.dropna()

    # Filter for standard human/mouse chromosomes to keep the plot clean
    target_chroms = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY', 'chrM', 'X', 'Y', 'M']
    df = df[df['chrom'].astype(str).isin(target_chroms)]

    if df.empty:
        print("No standard chromosomes found. Skipping panel plot.")
        return

    sns.set_theme(style="whitegrid")
    # FacetGrid creates the "Panel" effect
    g = sns.FacetGrid(df, col="chrom", col_wrap=4, sharex=False, height=3, aspect=1.2)
    g.map(sns.violinplot, "value", color="salmon", orient='h')

    g.set_titles("{col_name}")
    g.set_axis_labels("Value", "")
    plt.subplots_adjust(top=0.9)
    g.fig.suptitle(f'Per-Chromosome Distribution: {os.path.basename(input_file)}')

    plt.savefig(output_file)
    plt.close()
    print(f"Violin panel saved to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Genomic data visualization tool.")
    parser.add_argument('input', help="Path to input BED/TSV file")
    parser.add_argument('-o', '--output', default="plot.png", help="Base name for output files")
    parser.add_argument('-c', '--column', type=int, default=7, help="1-based column index to plot (Default: 7)")
    parser.add_argument('--panel', action='store_true', help="Generate per-chromosome violin panel")

    args = parser.parse_args()
    col_idx = args.column - 1

    # Run Histogram
    directory = os.path.dirname(args.output)
    filename = os.path.basename(args.output)

    plot_histogram(args.input, args.output, col_idx)

    if args.panel:
        panel_output = os.path.join(directory, f"panel_{filename}")
        plot_violin_panel(args.input, panel_output, col_idx)
