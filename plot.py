import pandas as pd, numpy as np, matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'results.csv'); supp=pd.read_csv(p/'supplement_results.csv'); supp['external_shift']=0.0
d=pd.concat([d,supp],ignore_index=True); q=d[d.theta==0]
cases=[('Concurrent only',0,0,'20 controls only'),('Exact copies, naive',200,0,'+200 exact copies\nnaive SE'),('Resampled, naive',100,0,'+100 resampled\nnaive SE'),('Resampled, naive',200,0,'+200 resampled\nnaive SE'),('Resampled, naive',1000,0,'+1,000 resampled\nnaive SE'),('Resampled, conditional SE',1000,0,'+1,000 resampled\ncorrect SE'),('Independent external, pooled',100,0,'+100 external\ncompatible'),('Independent external, pooled',100,-.25,'+100 external\n−0.25 SD shift')]
v=pd.DataFrame([q[(q.method==a)&(q.extra_rows==b)&(q.external_shift==c)].iloc[0] for a,b,c,_ in cases])
labs=[l for *_,l in cases]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.titleweight':'bold','axes.labelcolor':'#24374a'})
fig,axs=plt.subplots(1,2,figsize=(13,6.8),sharey=True,gridspec_kw={'wspace':.12})
colors=['#254863','#cf7250','#cf7250','#cf7250','#cf7250','#254863','#398986','#cf7250']
y=np.arange(len(labs))
for ax,val,target,title in [(axs[0],v.rejection*100,2.5,'False-positive rate (%)'),(axs[1],v.coverage*100,95,'95% interval coverage (%)')]:
    ax.barh(y,val,color=colors,height=.65)
    ax.axvline(target,color='#283e51',ls='--',lw=1.4)
    for k,x in enumerate(val):
        if ax==axs[0]: ax.text(x+.25,k,f'{x:.2f}%',va='center',color='#24374a',fontweight='bold')
        else: ax.text(x-2,k,f'{x:.2f}%',va='center',ha='right',color='white',fontweight='bold')
    ax.set_title(title,pad=10);ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True)
axs[0].set_xlim(0,16);axs[1].set_xlim(0,105)
axs[0].set_yticks(y,labs);axs[0].invert_yaxis();axs[1].tick_params(axis='y',left=False)
fig.subplots_adjust(left=.23,right=.97,top=.78,bottom=.18)
fig.text(.06,.93,'More records ≠ more evidence',fontsize=25,fontweight='bold',color='#18334d')
fig.text(.06,.866,'The Synthetic Sample Size Illusion | Gaussian trial, 20 treated + 20 concurrent controls',fontsize=12,color='#456579')
fig.text(.06,.075,'200,000 simulated trials per scenario • true treatment effect = 0 • known common SD = 1 • one-sided 2.5% test',fontsize=10,color='#456579')
fig.text(.06,.042,'Source: Nooscend illustrative simulation, not results reported by either preprint. Negative external shift favors treatment.',fontsize=9,color='#456579')
fig.savefig(p/'synthetic_sample_size.png',dpi=180,bbox_inches='tight',facecolor='white')
