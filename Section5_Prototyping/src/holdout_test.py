"""Hold-out test of GCAR gap filling (report section 5.2.3).

Hides 10 % of real readings in 20 wells per variable, re-predicts them with the GCAR
conditional simulation used in impute_gcar.py, and compares with linear interpolation
and the well median. Usage:  python holdout_test.py ../data/South_Wake_Landfill.db ../results/gcar_imputation_holdout.csv
"""
import sys, sqlite3, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy import stats
import gcar_prototype as g
from impute_gcar import PRIMARY, conditional_fill
d=pd.read_sql('select * from monitoring',sqlite3.connect(sys.argv[1]))
d['_t']=pd.to_datetime(d.record_date); d=d.sort_values(['point_id','_t','source_row'])
rng=np.random.default_rng(7); rows=[]
for col in ['ch4','adj_flow_scfm','adj_diff_press_h2o','sys_pressure_h2o']:
    lo,hi,zt,dec=PRIMARY[col]
    wells=[p for p,gp in d.groupby('point_id') if gp[col].notna().sum()>=100 and gp[col].nunique()>=10]
    wells=list(rng.choice(wells,size=min(20,len(wells)),replace=False))
    T=[];G1=[];GM=[];LI=[];MED=[];COV=[];W=[]
    for p in wells:
        x=d.loc[d.point_id==p,col].to_numpy(float); ok=np.where(np.isfinite(x))[0]
        hold=rng.choice(ok[1:-1],size=max(3,len(ok)//10),replace=False); xt=x.copy(); xt[hold]=np.nan
        okk=np.isfinite(xt); lower=max(lo,np.nanmin(xt)) if zt==-np.inf else lo
        P=g.fit_gaussian_copula_ar(xt,max_p=3,lower=lower,upper=hi,zero_thresh=zt,calibrate=True,rng=rng)
        z=np.full(len(x),np.nan); z[okk]=g.to_normal_scores(xt[okk],P['marg'],rng)
        draws=np.array([g.marginal_ppf(stats.norm.cdf(conditional_fill(z,P['phi'],rng)[hold]),P['marg'],rng) for _ in range(30)])
        li=pd.Series(xt).interpolate(limit_direction='both').values[hold]
        T+=list(x[hold]);G1+=list(draws[0]);GM+=list(np.median(draws,0));LI+=list(li);MED+=[np.nanmedian(xt)]*len(hold)
        lo5,hi95=np.quantile(draws,[.05,.95],0); COV+=list((x[hold]>=lo5)&(x[hold]<=hi95))
    T,G1,GM,LI,MED=map(np.array,(T,G1,GM,LI,MED))
    mae=lambda a:np.mean(np.abs(a-T))
    rows.append(dict(column=col,wells=len(wells),held_out=len(T),
        MAE_gcar_single_draw=mae(G1),MAE_gcar_median_of_30=mae(GM),MAE_linear_interp=mae(LI),MAE_well_median=mae(MED),
        cov90_gcar=np.mean(COV),sd_truth=T.std(),sd_gcar=G1.std(),sd_linear=LI.std(),
        KS_gcar_vs_truth=stats.ks_2samp(G1,T).statistic,KS_linear_vs_truth=stats.ks_2samp(LI,T).statistic))
R=pd.DataFrame(rows).round(3); print(R.T.to_string()); R.to_csv(sys.argv[2] if len(sys.argv) > 2 else 'gcar_imputation_holdout.csv',index=False)
