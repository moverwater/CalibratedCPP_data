"""Felid figures: clade-age densities (cats_comparison_plot.pdf) and JS divergences
(cats_jsd_barplot.pdf) under the calibrated and regular tree priors.

    python plot_output.py            # the figures of the paper (Fig. 3 and Fig. S8)

For each analysis it pools the five chains <analysis>-rep*.log in --runs (default
../../outputs/felids/reruns), after dropping the first --burnin fraction (default 0.4)
of each, and writes the figures to --out (default: this script's folder). It also
prints the JS divergences quoted in the text.
"""
import argparse
import pandas as pd
import matplotlib.pyplot as plt
# Helvetica and the other settings shared by all paper figures (scripts/paper.mplstyle)
import pathlib as _pathlib
plt.style.use(next(p / "paper.mplstyle" for p in _pathlib.Path(__file__).resolve().parents
                   if (p / "paper.mplstyle").exists()))
import seaborn as sns
import os
from pathlib import Path
import numpy as np
from scipy.stats import gaussian_kde
from scipy.spatial.distance import jensenshannon

# --- 1. SETUP ---
SCRIPT_DIR = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--runs", type=Path, default=SCRIPT_DIR.parent.parent / "outputs" / "felids" / "reruns",
                    help="folder of replicate logs <analysis>-rep<N>.log to pool")
parser.add_argument("--out", type=Path, help="folder for the figures (default: this script's folder)")
parser.add_argument("--burnin", type=float, default=0.4, help="fraction of each log dropped as burn-in")
args = parser.parse_args()
RUNS_DIR = args.runs.resolve()
OUT_DIR = args.out.resolve() if args.out else SCRIPT_DIR.resolve()
OUT_DIR.mkdir(parents=True, exist_ok=True)
os.chdir(SCRIPT_DIR)

# --- 2. CONFIGURATION ---
target_columns = [
    'mrca.age(TaxonSet1)',
    'mrca.age(TaxonSet2)',
    'mrca.age(TaxonSet3)'
]

file_map = [
    # PRIOR FILES
    ('cats-sample_from_prior_uniform_mrca_b3.log.gz', 'Prior', 'Calibrated Tree Prior'),
    ('cats-sample_from_prior_uniform_mrca_not_conditioned_b3.log.gz', 'Prior', 'Regular Tree Prior'),

    # HALF FILES
    ('cats-half_uniform_mrca_b3.log.gz', 'Half Alignment', 'Calibrated Tree Prior'),
    ('cats-half_uniform_mrca_not_conditioned_b3.log.gz', 'Half Alignment', 'Regular Tree Prior'),

    # FULL FILES
    ('cats-full_uniform_mrca_b3.log.gz', 'Full Alignment', 'Calibrated Tree Prior'),
    ('cats-full_uniform_mrca_not_conditioned_b3.log.gz', 'Full Alignment', 'Regular Tree Prior')
]

burnin_fraction = args.burnin

# --- 3. HELPER FUNCTION ---
def read_log(path):
    """One trace with the burn-in fraction removed from its start."""
    df = pd.read_csv(path, sep='\t', comment='#')
    return df.iloc[int(len(df) * burnin_fraction):]

def load_all_data(file_map):
    all_data = []

    for filename, analysis_type, condition_type in file_map:
        stem = filename.removesuffix('.log.gz')
        reps = sorted(RUNS_DIR.glob(f"{stem}-rep*.log"))
        if reps:
            try:
                df = pd.concat([read_log(p) for p in reps], ignore_index=True)
                filename = f"{stem}-rep*.log ({len(reps)} replicates, {len(df)} samples)"
                cols = [c for c in target_columns if c in df.columns]
                if cols:
                    df = df.copy()

                    melted = df[cols].melt(var_name='TaxonSet', value_name='Age')
                    melted['Analysis'] = analysis_type
                    melted['Condition'] = condition_type

                    melted['TaxonSet'] = melted['TaxonSet'].str.replace('mrca.age(', '', regex=False).str.replace(')', '', regex=False)
                    all_data.append(melted)
                    print(f"Loaded: {filename}")
                else:
                    print(f"Warning: Targets not found in {filename}")
            except Exception as e:
                print(f"Error reading {filename}: {e}")
        else:
            print(f"File not found: {filename}")

    if all_data:
        return pd.concat(all_data, ignore_index=True)
    return pd.DataFrame()

# --- 4. LOAD DATA ---
df = load_all_data(file_map)

if df.empty:
    print("No data loaded.")
    exit()

# --- 5. PLOTTING THE HISTOGRAMS ---
# Figures are drawn at the width they are printed in main.tex (A4, 1in margins:
# \linewidth = 6.24in), so the font sizes below are the sizes on the page.
LINEWIDTH_IN = 6.24
plt.rcParams.update({
    'font.size': 8,
    'axes.titlesize': 8,
    'axes.labelsize': 8,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'legend.title_fontsize': 7,
    'axes.linewidth': 0.6,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
    'xtick.major.size': 2.5,
    'ytick.major.size': 2.5,
    'pdf.fonttype': 42,      # Ensures fonts embed correctly in the PDF
    'ps.fonttype': 42
})

# included at 0.78\linewidth
fig, axes = plt.subplots(3, 3, figsize=(0.78 * LINEWIDTH_IN, 4.4), constrained_layout=True)

taxon_sets = [c.replace('mrca.age(', '').replace(')', '') for c in target_columns]
analysis_types = ['Prior', 'Half Alignment', 'Full Alignment']
colors = {'Calibrated Tree Prior': 'tab:blue', 'Regular Tree Prior': 'tab:orange'}

title_map = {
    'TaxonSet1': 'Clade 1',
    'TaxonSet2': 'Clade 2',
    'TaxonSet3': 'Clade 3'
}

for row_idx, analysis in enumerate(analysis_types):
    subset_analysis = df[df['Analysis'] == analysis]

    for col_idx, taxon in enumerate(taxon_sets):
        ax = axes[row_idx, col_idx]
        data_to_plot = subset_analysis[subset_analysis['TaxonSet'] == taxon]

        if not data_to_plot.empty:
            sns.histplot(
                data=data_to_plot,
                x='Age',
                hue='Condition',
                fill=True,
                palette=colors,
                alpha=0.4,
                ax=ax,
                common_norm=False,
                element="step",
                stat="density",
                linewidth=0.5
            )

            display_name = title_map.get(taxon, taxon)
            # clade names head the columns, the data setting labels the rows
            ax.set_title(display_name if row_idx == 0 else "", fontweight='bold')
            ax.set_xlabel("Age (Ma)" if row_idx == 2 else "")
            ax.set_ylabel(f"$\\bf{{{analysis.replace(' ', '~')}}}$\nDensity" if col_idx == 0 else "")

            if ax.get_legend():
                if row_idx == 0 and col_idx == 0:
                    legend_handles = ax.get_legend().legend_handles
                    legend_labels = [t.get_text() for t in ax.get_legend().get_texts()]
                ax.get_legend().remove()
        else:
            ax.set_visible(False)

# one shared legend in a row along the bottom: it is as wide as a panel, so it
# would cover the densities inside any of them
fig.legend(legend_handles, legend_labels, loc='outside lower center', ncol=2, frameon=False)
plt.savefig(OUT_DIR / "cats_comparison_plot.pdf", format='pdf', bbox_inches='tight', pad_inches=0.02)

# --- 6. JENSEN-SHANNON DIVERGENCE COMPUTATION ---
jsd_records = []

for analysis in analysis_types:
    subset_analysis = df[df['Analysis'] == analysis]

    for taxon in taxon_sets:
        display_name = title_map.get(taxon, taxon)
        data_taxon = subset_analysis[subset_analysis['TaxonSet'] == taxon]

        cond_data = data_taxon[data_taxon['Condition'] == 'Calibrated Tree Prior']['Age'].values
        not_cond_data = data_taxon[data_taxon['Condition'] == 'Regular Tree Prior']['Age'].values

        if len(cond_data) > 1 and len(not_cond_data) > 1:
            min_val = min(cond_data.min(), not_cond_data.min())
            max_val = max(cond_data.max(), not_cond_data.max())
            grid = np.linspace(min_val, max_val, 1000)

            kde_cond = gaussian_kde(cond_data)(grid)
            kde_not_cond = gaussian_kde(not_cond_data)(grid)

            p = kde_cond / np.sum(kde_cond)
            q = kde_not_cond / np.sum(kde_not_cond)

            js_dist = jensenshannon(p, q, base=2.0)
            js_div = js_dist ** 2

            jsd_records.append({
                'Analysis': analysis,
                'Clade': display_name,
                'JSD': js_div
            })

df_jsd = pd.DataFrame(jsd_records)

# --- 7. PLOT THE JSD BARPLOT ---
# included at 0.46\linewidth
fig2, ax2 = plt.subplots(figsize=(0.46 * LINEWIDTH_IN, 2.1), constrained_layout=True)

# Define distinct colors for the Analysis Types
analysis_colors = {
    'Prior': 'tab:gray',
    'Half Alignment': 'tab:blue',
    'Full Alignment': 'tab:green'
}

sns.barplot(
    data=df_jsd,
    x='Clade',          # <-- Groups the bars by Clade along the X-axis
    y='JSD',
    hue='Analysis',     # <-- Colors the bars by Prior, Half, Full
    hue_order=analysis_types, # Keeps the colors in chronological order
    order=['Clade 1', 'Clade 2', 'Clade 3'], # Keeps Clades in order
    palette=analysis_colors,
    ax=ax2,
    edgecolor='black',
    linewidth=0.5
)

# Formatting the plot
ax2.set_ylabel('JS divergence')
ax2.set_xlabel('')

# Customize the legend to reflect the new Hue
# upper right: the Clade 3 bars are short, so the corner above them is empty
sns.move_legend(ax2, "upper right", title=None, frameon=False, handlelength=1.0,
                handletextpad=0.4, borderaxespad=0.3)

plt.savefig(OUT_DIR / "cats_jsd_barplot.pdf", format='pdf', bbox_inches='tight', pad_inches=0.02)

print(f"Saved {OUT_DIR / 'cats_comparison_plot.pdf'} and {OUT_DIR / 'cats_jsd_barplot.pdf'}")
print(df_jsd.pivot(index="Analysis", columns="Clade", values="JSD").loc[analysis_types].round(4).to_string())