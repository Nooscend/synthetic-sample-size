"""Illustrative known-variance Gaussian trial. No real patient data."""
import sys, numpy as np, pandas as pd, scipy
from scipy.stats import norm
from pathlib import Path
out=Path(__file__).resolve().parent
rng=np.random.default_rng(20261225)
B=200_000; n=20; z=norm.ppf(.975)
C=rng.normal(size=(B,n)); T=rng.normal(size=(B,n))
cm=C.mean(axis=1); tm=T.mean(axis=1)
base=tm-cm
rows=[]
def report(label, M, b, x, se, exact_var=None):
    se=np.broadcast_to(se,x.shape)
    for theta in [0.,.5]:
        est=x+theta
        p=np.mean(est>z*se)
        cover=np.mean(abs(est-theta)<=z*se)
        rows.append(dict(method=label,extra_rows=M,external_shift=b,theta=theta,
                         trials=B,bias=np.mean(est-theta),empirical_sd=np.std(est,ddof=1),
                         mean_se=np.mean(se),rmse=np.sqrt(np.mean((est-theta)**2)),
                         rejection=p,rejection_mcse=np.sqrt(p*(1-p)/B),
                         coverage=cover,coverage_mcse=np.sqrt(cover*(1-cover)/B),
                         exact_rejection= np.mean(norm.sf((z*se-theta+b*M/(n+M))/np.sqrt(exact_var))) if exact_var is not None else np.nan,
                         exact_coverage= np.mean(norm.cdf((z*se+b*M/(n+M))/np.sqrt(exact_var))-norm.cdf((-z*se+b*M/(n+M))/np.sqrt(exact_var))) if exact_var is not None else np.nan))
report("Concurrent only",0,0,base,np.sqrt(2/n),2/n)
# Each of 20 observed controls is copied 10 times. The mean is unchanged.
report("Exact copies, naive",200,0,base,np.sqrt(1/n+1/(n+200)),2/n)
report("Exact copies, correct",200,0,base,np.sqrt(2/n),2/n)
for M in [100,1000]:
    counts=rng.multinomial(M,np.full(n,1/n),size=B)
    w=(counts+1)/(M+n)
    assert np.allclose(w.sum(axis=1),1)
    aug=tm-(C*w).sum(axis=1)
    v=1/n+(w*w).sum(axis=1)
    report("Resampled, naive",M,0,aug,np.sqrt(1/n+1/(n+M)),v)
    report("Resampled, conditional SE",M,0,aug,np.sqrt(v),v)
    # Exact unconditional variance, random weights independent of outcomes.
    assert abs(np.mean(v)-(2/n+M*(1-1/n)/(n+M)**2))<.0001
    del counts,w,v,aug
# Independent external mean of M observations, common variance 1.
# Sampling a normal mean is distributionally exact; the records are not stored.
M=100
ext=rng.normal(scale=1/np.sqrt(M),size=B)
for b in [-.5,-.25,0,.25,.5]:
    contrast=tm-(n*cm+M*(ext+b))/(n+M)
    v=1/n+1/(n+M)
    report("Independent external, pooled",M,b,contrast,np.sqrt(v),v)
df=pd.DataFrame(rows)
# Check sim versus analytic conditional distribution integrated over sampled weights.
for col in ["rejection","coverage"]:
    se=df[col+"_mcse"]
    diff=abs(df[col]-df["exact_"+col])
    assert (diff<5.5*se+1/B).all(), (col,diff.max())
assert abs(df.query('method=="Concurrent only" and theta==0').rejection.iloc[0]-.025)<.002
df.to_csv(out/'results.csv',index=False,float_format='%.9f')
print("Python",sys.version.split()[0],"numpy",np.__version__,"scipy",scipy.__version__)
print("Seed 20261225; 200,000 paired simulated trials per scenario; all analytical agreement checks passed.")
print(df[['method','extra_rows','external_shift','theta','bias','empirical_sd','mean_se','rejection','coverage','exact_rejection']].to_string(index=False))
