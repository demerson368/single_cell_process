import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv('CVSn2c_GFP_coverage.txt', sep='\t',names=['chrom','pos','depth'])

fig, ax = plt.subplots(figsize=(14,4))
ax.fill_between(df['pos'], df['depth'], alpha=0.7, color='steelblue')

# Gene boundary lines
genes = [('Rabies CVSn2c N',1,1353), ('Rabies CVSn2c P',1404,2297), ('Rabies CVSn2c M',2348,2986),('Rabies CVSn2c GFP',3037,3756), ('Rabies CVSn2c L',3807,10190)]

colors = ['red','orange','green','lime','purple']
for (name,start,end), col in zip(genes, colors):
    ax.axvspan(start, end, alpha=0.1, color=col, label=name)
    ax.text((start+end)/2, ax.get_ylim()[1]*0.9, name,
            ha='center', fontsize=9, color=col)


ax.set_xlabel('Position on CVSn2c GFP')
ax.set_ylabel('Read depth')
ax.set_title('Read coverage across CVSn2c_GFP construct')
ax.legend(loc='upper right', fontsize=8)
plt.tight_layout()
plt.savefig('J50_CVSn2c_GFP_coverage.png', dpi=150, bbox_inches='tight')
