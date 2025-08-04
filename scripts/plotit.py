import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os

def plotit(input_dir, output_file):
    pop = input_dir.split('_')[0]
    short_read = {}
    long_read = {}
    for file in os.listdir(input_dir):
        name = ' '.join(file.split('-')[0].split('_'))
        df = pd.read_csv(os.path.join(input_dir, file), sep='\t')
        het = []
        for row in df.itertuples():
            het.append(row[3] / (row[2] + row[3] + row[4]))

        if 'short' in file:
            short_read[name] = het
        elif 'long' in file:
            long_read[name] = het

    asm = plt.boxplot([h for h in short_read.values()][0], showfliers=True, patch_artist=True, tick_labels=[""])
    #asm = plt.violinplot([h for h in short_read.values()][0], showmedians=True, showextrema=False)
    a17 = plt.boxplot([h for h in short_read.values()][1], showfliers=True, patch_artist=True, tick_labels=[""], positions=[1.152])
    #a17 = plt.violinplot([h for h in short_read.values()][1], positions=[1.5], showmedians=True, showextrema=False)

    mid = (1 + 1.152) / 2
    plt.xticks([mid], ['F66027'])

    for bp in a17['boxes']: bp.set_facecolor(asm["medians"][0].get_c())
    for med in a17['medians']: med.set_color(asm["boxes"][0].get_facecolor())

    plt.ylabel('Heterozygosity rate')
    plt.xlabel('Populations')
    plt.title('Distribution of heterozygosity rate')
    plt.legend([asm["boxes"][0], a17["boxes"][0]], ['Assembly', 'A17'], loc='upper right')
    #plt.legend([asm["bodies"][0], a17["bodies"][0]], ['Assembly', 'A17'], loc='upper right')

    plt.tight_layout()
    plt.savefig('boxplot.png', dpi=300)