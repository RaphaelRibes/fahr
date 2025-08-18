import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os
import json
from scipy.stats import wilcoxon, kruskal

code_to_localite = {
    'F11018': 'Narbonne',
    'F11023': 'Durban',
    'F66014': 'Salse',
    'F66027': 'Banyuls',
    'F34065': 'Salagou',
    'F20043': 'L\'argentella',
    'F20089': 'Cap Corse',
    'ESP099': 'VdR'
}

short_read = {
    'A17': {},
    'Assembly': {}
              }

for file in os.listdir("results/counted"):
    name = file.split('-')
    df = pd.read_csv(os.path.join("results/counted", file), sep='\t')
    het = []
    for row in df.itertuples():
        het.append(row[3] / (row[2] + row[3] + row[4]))

    short_read[name[0].capitalize()][name[2].split('_')[-2]] = het

keys = []
# Sort by key
for key in short_read:
    short_read[key] = dict(sorted(short_read[key].items(), key=lambda item: item[0]))
    keys = list(short_read[key].keys())


# remove assembly F34065
if 'F34065' in keys: del keys[keys.index('F34065')]

pop_diff = {}

for pop in keys:
    diff = (np.array(short_read['Assembly'][pop]) - np.array(short_read['A17'][pop])) / np.array(short_read['A17'][pop])
    #diff = ((np.array(short_read['Assembly'][pop]) - np.array(short_read['A17'][pop]))**2 / np.array(short_read['Assembly'][pop]))**0.5
    pop_diff[pop] = diff

print("Wilcoxon signed-rank test for each population:")
significant_pops = []
for pop in keys:
    stat, p_value = wilcoxon(pop_diff[pop], alternative='two-sided')
    print(f"Population: {code_to_localite[pop]} ({pop})")
    print(f"  Statistic: {stat:.4f}, p-value: {p_value:.4f}")
    if p_value < 0.05:
        print("  The median of the differences is significantly different from zero.")
        significant_pops.append(pop)
    else:
        print("  The median of the differences is not significantly different from zero.")
    print("-" * 20)

if len(significant_pops) > 1:
    print("\nKruskal-Wallis test for populations with significant differences from zero:")
    significant_pop_diffs = [pop_diff[pop] for pop in significant_pops]
    stat, p_value = kruskal(*significant_pop_diffs)
    print(f"  Populations tested: {[code_to_localite[p] for p in significant_pops]}")
    print(f"  Statistic: {stat:.4f}, p-value: {p_value:.4f}")
    if p_value < 0.05:
        print("  There is a significant difference between the medians of these populations.")
    else:
        print("  There is no significant difference between the medians of these populations.")
    print("-" * 20)


plt.figure(figsize=(10, 6))
plt.xlabel('Population')
plt.ylabel(r'Différence d\'hétérozygotie ($D_i$)')
plt.axhline(0, color='black', linestyle='--')
#plt.bar(keys, [np.mean(pop_diff[pop]) for pop in keys], capsize=5)
plt.boxplot([pop_diff[pop] for pop in keys], positions=np.arange(len(keys)), patch_artist=True, showfliers=True, tick_labels=[code_to_localite[k] for k in keys])
#plt.violinplot([pop_diff[pop] for pop in keys], positions=np.arange(len(keys)), showmedians=True)
plt.xticks(ticks=np.arange(len(keys)), labels=[code_to_localite[k] for k in keys])
plt.tight_layout()
plt.savefig('results/het_diff.png', dpi=300)
plt.close()


plt.figure(figsize=(len(keys)*2, 6))

asm = plt.boxplot([short_read['Assembly'][k] for k in keys],
                  showfliers=True, patch_artist=True, tick_labels=[""] * len(keys), widths=0.33)
a17 = plt.boxplot([short_read['A17'][k] for k in keys],
                  showfliers=True, patch_artist=True, tick_labels=[""] * len(keys),
                  positions=[0.35 + i for i in range(1, len(keys) + 1)], widths=0.33)

mid = [0.175 + i for i in range(1, len(keys) + 1)]

plt.xticks(mid, [code_to_localite[k] for k in keys])


for bp in a17['boxes']: bp.set_facecolor(asm["medians"][0].get_c())
for med in a17['medians']: med.set_color(asm["boxes"][0].get_facecolor())

plt.ylabel('Taux d\'hétérozygotie')
plt.xlabel('Populations')
plt.legend([asm["boxes"][0], a17["boxes"][0]], ['Assembly', 'A17'], loc='upper right')

plt.ylim(0)

plt.tight_layout()
plt.savefig('results/boxplot.png', dpi=300)
exit(0)