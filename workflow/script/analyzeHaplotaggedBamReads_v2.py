import pysam
import pandas as pd
import numpy as np
import argparse
import sys
import math
from modbampy import ModBam
from sklearn.mixture import GaussianMixture
from scipy.stats import norm, ttest_ind, mannwhitneyu

def extract_mod_rates_phased(bam_path, chrom, start, end, min_overlap_frac=0.0, mod_type='m', threshold_ratio=0.5):
    hp1_rates, hp2_rates, all_rates = [], [], []
    n_unphased = 0
    total_sites_in_region = 0
    hp1_total_c, hp2_total_c = 0, 0
    region_len = end - start

    chrom = str(chrom)
    bit_threshold = int(round(threshold_ratio * 255))
    bit_unmod_threshold = 255 - bit_threshold

    try:
        hp_dict = {}
        with pysam.AlignmentFile(bam_path, "rb") as samfile:
            for p_read in samfile.fetch(chrom, start, end):
                if p_read.has_tag("HP"):
                    hp_dict[p_read.query_name] = p_read.get_tag("HP")

        with ModBam(bam_path) as mod_bam:
            for read in mod_bam.reads(chrom, start, end):
                r_start, r_end = read.reference_start, read.reference_end
                overlap_len = min(end, r_end) - max(start, r_start)
                if (overlap_len / region_len) < min_overlap_frac:
                    continue

                hp_tag = hp_dict.get(read.query_name, None)
                m_count, u_count = 0, 0
                for pos_mod in read.mod_sites:
                    if not (start <= pos_mod[1] < end): continue
                    if ('m' if pos_mod[6] in ('m', '5mC') else None) != mod_type: continue

                    prob = pos_mod[7]
                    if prob >= bit_threshold: m_count += 1
                    elif prob <= bit_unmod_threshold: u_count += 1

                total_sites = m_count + u_count
                if total_sites > 0:
                    rate = m_count / total_sites
                    all_rates.append(rate)
                    total_sites_in_region += total_sites
                    if hp_tag == 1:
                        hp1_rates.append(rate)
                        hp1_total_c += total_sites
                    elif hp_tag == 2:
                        hp2_rates.append(rate)
                        hp2_total_c += total_sites
                    else:
                        n_unphased += 1
    except Exception as e:
        print(f"Error processing {chrom}:{start}-{end}: {e}", file=sys.stderr)

    return hp1_rates, hp2_rates, all_rates, total_sites_in_region, n_unphased, hp1_total_c, hp2_total_c

def calculate_or(a, b, c, d):
    return ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))

def assign_to_fixed_clusters(rates, low_mu, low_std, high_mu, high_std):
    low_count, high_count = 0, 0
    for r in rates:
        p_low = norm.pdf(r, low_mu, low_std)
        p_high = norm.pdf(r, high_mu, high_std)
        if p_high > p_low: high_count += 1
        else: low_count += 1
    return low_count, high_count

def process_pipeline(bam_path, bed_file, output_tsv, min_overlap, threshold_ratio, ref_stats_path=None):
    results = []
    with pysam.AlignmentFile(bam_path, "rb") as f:
        valid_refs = set(f.references)

    ref_df = pd.read_csv(ref_stats_path, sep='\t').set_index('Region') if ref_stats_path else None

    try:
        df_bed = pd.read_csv(bed_file, sep='\t', header=None, comment='#')
        regions = df_bed.iloc[:, :3]
        regions.columns = ['chrom', 'start', 'end']
    except Exception as e:
        print(f"Error reading BED: {e}"); return

    for i, row in regions.iterrows():
        c, s, e = str(row.chrom).strip(), int(row.start), int(row.end)
        if c not in valid_refs: continue

        region_str = f"{c}:{s}-{e}"
        hp1, hp2, all_r, total_c, n_unphased, hp1_c, hp2_c = extract_mod_rates_phased(
            bam_path, c, s, e, min_overlap, threshold_ratio=threshold_ratio
        )

        n_all = len(all_r)
        if n_all < 2: continue

        m1, m2 = np.mean(hp1) if hp1 else 0.0, np.mean(hp2) if hp2 else 0.0
        t_pval, mw_pval = np.nan, np.nan
        if len(hp1) > 1 and len(hp2) > 1:
            _, t_pval = ttest_ind(hp1, hp2, equal_var=False)
            _, mw_pval = mannwhitneyu(hp1, hp2, alternative='two-sided')

        total_phased = len(hp1) + len(hp2)
        stats = {
            'Region': region_str, 'N_All': n_all, 'N_HP1': len(hp1), 'N_HP2': len(hp2), 'N_Unphased': n_unphased,
            'Unphased_ratio': n_unphased / n_all if n_all > 0 else np.nan,
            'N_HP1_ratio': len(hp1) / total_phased if total_phased > 0 else np.nan,
            'N_HP2_ratio': len(hp2) / total_phased if total_phased > 0 else np.nan,
            'Mean_All': np.mean(all_r), 'Mean_HP1': m1, 'Mean_HP2': m2, 'Mean_Diff_HP2_HP1': m2 - m1,
            'Log2FC_HP2_vs_HP1': math.log2((m2 + 1e-6) / (m1 + 1e-6)),
            'T-Test_Pval': t_pval, 'MW-U_Pval': mw_pval,
            'Mean_CpG_Per_Read_All': total_c / n_all if n_all > 0 else 0,
            'Mean_CpG_Per_Read_HP1': hp1_c / len(hp1) if hp1 else 0,
            'Mean_CpG_Per_Read_HP2': hp2_c / len(hp2) if hp2 else 0
        }

        # GMM Logic
        if ref_df is not None and region_str in ref_df.index:
            means = [ref_df.loc[region_str, 'GMM_Low_Mean'], ref_df.loc[region_str, 'GMM_High_Mean']]
            stds = [ref_df.loc[region_str, 'GMM_Low_Std'], ref_df.loc[region_str, 'GMM_High_Std']]
            # Attempt to load weights from reference if they exist
            weights = [ref_df.loc[region_str, 'GMM_Low_Weight'] if 'GMM_Low_Weight' in ref_df.columns else np.nan,
                       ref_df.loc[region_str, 'GMM_High_Weight'] if 'GMM_High_Weight' in ref_df.columns else np.nan]

            h1_c1, h1_c2 = assign_to_fixed_clusters(hp1, means[0], stds[0], means[1], stds[1])
            h2_c1, h2_c2 = assign_to_fixed_clusters(hp2, means[0], stds[0], means[1], stds[1])
        else:
            X = np.array(all_r).reshape(-1, 1)
            gmm = GaussianMixture(n_components=2, random_state=42).fit(X)
            idx = np.argsort(gmm.means_.flatten())
            means = gmm.means_.flatten()[idx]
            stds = np.sqrt(gmm.covariances_.flatten()[idx])
            weights = gmm.weights_.flatten()[idx]

            h1_c1, h1_c2 = (np.sum(gmm.predict(np.array(hp1).reshape(-1, 1)) == idx[0]),
                            np.sum(gmm.predict(np.array(hp1).reshape(-1, 1)) == idx[1])) if hp1 else (0,0)
            h2_c1, h2_c2 = (np.sum(gmm.predict(np.array(hp2).reshape(-1, 1)) == idx[0]),
                            np.sum(gmm.predict(np.array(hp2).reshape(-1, 1)) == idx[1])) if hp2 else (0,0)

        stats.update({
            'GMM_Low_Mean': means[0], 'GMM_High_Mean': means[1], 'GMM_Mean_Diff': means[1] - means[0],
            'GMM_Low_Std': stds[0], 'GMM_High_Std': stds[1],
            'GMM_Low_Weight': weights[0], 'GMM_High_Weight': weights[1],
            'HP1_Count_Low': h1_c1, 'HP1_Count_High': h1_c2,
            'HP2_Count_Low': h2_c1, 'HP2_Count_High': h2_c2,
            'Log2_Odds_Ratio': math.log2(calculate_or(h1_c1, h1_c2, h2_c1, h2_c2))
        })
        results.append(stats)
    pd.DataFrame(results).to_csv(output_tsv, sep='\t', index=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Haplotagged Methylation Analysis")
    parser.add_argument("--bam", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--min_overlap", type=float, default=0.0)
    parser.add_argument("--ref_stats", help="Reference TSV")
    parser.add_argument("--out", default="phased_stats.tsv")
    args = parser.parse_args()
    process_pipeline(args.bam, args.bed, args.out, args.min_overlap, args.threshold, args.ref_stats)
