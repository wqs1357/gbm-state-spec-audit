import io,os,sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
import numpy as np, pandas as pd
REP = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\r3_hardening"
SPECS = ['global_all_regress','global_all_none','global_detected_regress','global_detected_none',
         'sample_all_regress','sample_all_none','sample_detected_regress','sample_detected_none']
M=[];SAMP=None
for s in SPECS:
    d=pd.read_csv(os.path.join(REP,f"assign_148842_{s}.csv"))
    t=pd.crosstab(d['sample'],d['our_state']).reindex(columns=['AC','MES','NPC','OPC'],fill_value=0)
    if SAMP is None: SAMP=list(t.index)
    M.append(t.values)
M=np.stack(M)
DON=[x.split('-')[0][:5] for x in SAMP]
donors=sorted(set(DON)); print("donors",len(donors),donors)
print("per-donor specimens",{d:DON.count(d) for d in donors})
di={d:np.array([k for k,x in enumerate(DON) if x==d]) for d in donors}
def tv(c):
    p=c/c.sum(1,keepdims=True); return 0.5*np.abs(p-p[0]).sum(1)*100
for tag,seed in [("tv_donor10_a.csv",777),("tv_donor10_b.csv",2026),("tv_donor10_c.csv",31)]:
    rng=np.random.default_rng(seed); rows=[]; ns=[]
    for b in range(400):
        dd=rng.choice(donors,len(donors),replace=True)
        sel=np.concatenate([di[d] for d in dd]); ns.append(len(sel))
        rows.append(tv(M[:,sel,:].sum(1)))
    arr=np.array(rows); print(tag,arr.shape,"每rep标本数",min(ns),max(ns),"均值TV",np.round(arr.mean(0),2))
    df=pd.DataFrame(arr,columns=SPECS); df.insert(0,'rep_id',np.arange(len(df))); df.to_csv(os.path.join(OUT,tag),index=False)
