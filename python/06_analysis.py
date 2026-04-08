# python/06_analysis.py

import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

# ── Setup ─────────────────────────────────────────
os.makedirs('figures', exist_ok=True)
os.makedirs('results', exist_ok=True)

print("="*50)
print("PYTHON ANALYSIS (FINAL)")
print("="*50)

# ── Load data ─────────────────────────────────────
modules  = pd.read_csv('results/gene_modules.csv')
mt_corr  = pd.read_csv('results/module_trait_correlations.csv')
hub      = pd.read_csv('results/hub_genes_annotated.csv')

print(f"Total genes: {len(modules)}")
print(f"Modules: {modules['module_color'].nunique()}")
print(f"Annotated hub genes: {len(hub)}")

# ── Fix module colors (IMPORTANT FIX) ─────────────
def fix_color(c):
    c = str(c)
    if "grey" in c:
        return "grey"
    return c

modules['module_color'] = modules['module_color'].apply(fix_color)

# ── Figure 1: Module size distribution ────────────
plt.figure(figsize=(8,5))

module_sizes = modules['module_color'].value_counts()
module_sizes = module_sizes[module_sizes.index != 'grey']

plt.bar(range(len(module_sizes)), module_sizes.values)

plt.xlabel('Modules')
plt.ylabel('Gene count')
plt.title('Module Size Distribution')

plt.xticks(range(len(module_sizes)),
           module_sizes.index,
           rotation=45, ha='right')

plt.tight_layout()
plt.savefig('figures/module_sizes.png', dpi=150)
plt.close()

print("Saved: figures/module_sizes.png")

# ── Figure 2: Module–trait correlations ───────────
plt.figure(figsize=(8,6))

mt_plot = mt_corr.sort_values(
    'cor_HF', key=abs, ascending=False).head(15)

plt.barh(range(len(mt_plot)), mt_plot['cor_HF'])

plt.yticks(range(len(mt_plot)), mt_plot['module'])
plt.xlabel('Correlation with Heart Failure')
plt.title('Top Module–Trait Correlations')

plt.axvline(0)
plt.tight_layout()
plt.savefig('figures/module_trait_bar.png', dpi=150)
plt.close()

print("Saved: figures/module_trait_bar.png")

# ── Figure 3: Hub gene scatter ────────────────────
if len(hub) > 0:
    plt.figure(figsize=(7,6))

    plt.scatter(hub['MM'], hub['GS_HF'])

    plt.xlabel('Module Membership (MM)')
    plt.ylabel('Gene Significance (HF)')
    plt.title('Refined Hub Genes')

    # label top 5 genes
    top5 = hub.head(5)
    for _, row in top5.iterrows():
        plt.text(row['MM'], row['GS_HF'],
                 str(row['symbol']),
                 fontsize=8)

    plt.axvline(0.7, linestyle='--')
    plt.axhline(0.2, linestyle='--')

    plt.tight_layout()
    plt.savefig('figures/hub_genes_scatter.png', dpi=150)
    plt.close()

    print("Saved: figures/hub_genes_scatter.png")

# ── Final summary ─────────────────────────────────
print("\n" + "="*50)
print("RESULT SUMMARY")
print("="*50)

print(f"Total genes analysed: {len(modules)}")
print(f"Modules identified: {modules['module_color'].nunique() - 1}")
print(f"Final hub genes: {len(hub)}")

if len(hub) > 0:
    print("\nTop 5 hub genes:")
    print(hub[['symbol','MM','GS_HF']].head().to_string(index=False))

# ── Save summary ──────────────────────────────────
summary = {
    'total_genes': len(modules),
    'n_modules': modules['module_color'].nunique() - 1,
    'n_hub_genes': len(hub),
    'top_hub_gene': hub['symbol'].iloc[0] if len(hub) > 0 else 'NA'
}

pd.DataFrame([summary]).to_csv(
    'results/analysis_summary.csv', index=False)

print("\nSaved: results/analysis_summary.csv")
print("Python analysis complete!")
