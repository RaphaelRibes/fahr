import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os
import json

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
    print(f"Processing {key}...")
    short_read[key] = dict(sorted(short_read[key].items(), key=lambda item: item[0]))
    keys = list(short_read[key].keys())


# remove assembly F34065
if 'F34065' in keys: del keys[keys.index('F34065')]

pop_diff = {}

for pop in keys:
    diff = (np.array(short_read['Assembly'][pop]) - np.array(short_read['A17'][pop])) / np.array(short_read['A17'][pop]).sum()
    #diff = ((np.array(short_read['Assembly'][pop]) - np.array(short_read['A17'][pop]))**2 / np.array(short_read['Assembly'][pop]))**0.5
    print(f"Population: {pop}, Difference: {np.array(short_read['Assembly'][pop]) - np.array(short_read['A17'][pop])}")
    pop_diff[pop] = diff
print("Population differences:", pop_diff)
plt.figure(figsize=(10, 6))
plt.xlabel('Population')
plt.ylabel('Heterozygosity difference (Assembly vs A17)')
plt.axhline(0, color='black', linestyle='--')
#plt.bar(keys, [np.mean(pop_diff[pop]) for pop in keys], capsize=5)
plt.boxplot([pop_diff[pop] for pop in keys], positions=np.arange(len(keys)), patch_artist=True, showfliers=True, tick_labels=[code_to_localite[k] for k in keys])
plt.tight_layout()
plt.savefig('results/het_diff.png', dpi=300)
plt.close()


plt.figure(figsize=(10, 6))

asm = plt.boxplot([short_read['Assembly'][k] for k in keys],
                  showfliers=True, patch_artist=True, tick_labels=[""] * len(keys))
a17 = plt.boxplot([short_read['A17'][k] for k in keys],
                  showfliers=True, patch_artist=True, tick_labels=[""] * len(keys),
                  positions=[0.32 + i for i in range(1, len(keys) + 1)])

mid = [0.151 + i for i in range(1, len(keys) + 1)]

plt.xticks(mid, [code_to_localite[k] for k in keys])


for bp in a17['boxes']: bp.set_facecolor(asm["medians"][0].get_c())
for med in a17['medians']: med.set_color(asm["boxes"][0].get_facecolor())

plt.ylabel('Heterozygosity rate')
plt.xlabel('Populations')
plt.title('Distribution of heterozygosity rate')
plt.legend([asm["boxes"][0], a17["boxes"][0]], ['Assembly', 'A17'], loc='upper right')

plt.ylim(0)

plt.tight_layout()
plt.savefig('results/boxplot.png', dpi=300)
exit(0)