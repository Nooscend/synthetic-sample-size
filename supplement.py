"""V2 additions; separate random stream, no changes to V1 numbers."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm,t
p=Path(__file__).resolve().parent
B=200_000;n=20;z=norm.ppf(.975)
rng=np.random.default_rng(2026122502)
C=rng.normal(size=(B,n));T=rng.normal(size=(B,n)); cm=C.mean(1);tm=T.mean(1)
rows=[]
def save(method,M,contrast,se,critical,v=None):
    se=np.broadcast_to(se,contrast.shape)
    for theta in (0.,.5):
        est=contrast+theta
        reject=np.mean(est>critical*se); cov=np.mean(abs(est-theta)<=critical*se)
        exact_rej=np.mean(norm.sf((critical*se-theta)/np.sqrt(v))) if v is not None else np.nan
        exact_cov=np.mean(2*norm.cdf(critical*se/np.sqrt(v))-1) if v is not None else np.nan
        mcse=np.sqrt(reject*(1-reject)/B); cms=np.sqrt(cov*(1-cov)/B)
        if v is not None:
            assert abs(reject-exact_rej)<5.5*mcse+1/B
            assert abs(cov-exact_cov)<5.5*cms+1/B
        rows.append(dict(method=method,extra_rows=M,theta=theta,trials=B,bias=contrast.mean(),empirical_sd=contrast.std(ddof=1),mean_se=se.mean(),rmse=np.sqrt(np.mean(contrast**2)),rejection=reject,rejection_mcse=mcse,coverage=cov,coverage_mcse=cms,exact_rejection=exact_rej,exact_coverage=exact_cov))
# Fresh 200 bootstrap rows, weights sampled independently of values.
M=200
counts=rng.multinomial(M,np.full(n,1/n),size=B)
w=(counts+1)/(n+M);aug=tm-(C*w).sum(1);v=1/n+(w*w).sum(1)
assert abs(v.mean()-(2/n+M*(1-1/n)/(n+M)**2))<.0001
save("Resampled, naive",200,aug,np.sqrt(1/n+1/(n+M)),z,v)
save("Resampled, conditional SE",200,aug,np.sqrt(v),z,v)
# Estimate common variance by the ordinary pooled sample variance and naive degrees of freedom.
# The data-generating variance is still 1; estimation treats augmented rows as independent (intentionally wrong).
def naive_t(M, counts, name):
    ccount=counts+1;total=n+M; wc=ccount/total;ac=(wc*C).sum(1)
    ss_c=(ccount*(C-ac[:,None])**2).sum(1)
    ss_t=((T-tm[:,None])**2).sum(1)
    df=n+total-2;sp2=(ss_t+ss_c)/df
    se=np.sqrt(sp2*(1/n+1/total));delta=tm-ac
    save(name,M,delta,se,t.ppf(.975,df))
naive_t(0,np.zeros((B,n),dtype=np.int64),"Estimated SD, concurrent only")
naive_t(200,np.full((B,n),10,dtype=np.int64),"Estimated SD, exact copies naive")
naive_t(1000,rng.multinomial(1000,np.full(n,1/n),size=B),"Estimated SD, resampled naive")
d=pd.DataFrame(rows);d.to_csv(p/'supplement_results.csv',index=False,float_format='%.9f')
print("Seed 2026122502; 200000 paired trials per scenario; known-SD analytical assertions passed.")
print(d[['method','extra_rows','theta','rejection','coverage','exact_rejection','rejection_mcse']].to_string(index=False))
