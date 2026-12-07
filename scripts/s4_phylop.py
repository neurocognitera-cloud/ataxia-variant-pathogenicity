import pyBigWig, pandas as pd, numpy as np
df=pd.read_parquet('clinvar_raw.parquet')
bw=pyBigWig.open('https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw')
out=[]
for g,s in df.groupby('gene'):
    ch=s.chrom.iloc[0]; a=int(s.pos.min())-1; b=int(s.pos.max())+5
    vals=np.array(bw.values(ch,a,b),dtype=float)
    for idx,r in s.iterrows():
        i=r.pos-1-a
        n=max(len(r.ref),1)
        seg=vals[i:i+n]
        out.append((idx, float(seg[0]) if len(seg) else np.nan, float(np.nanmax(seg)) if len(seg) and not np.all(np.isnan(seg)) else np.nan))
    print(g,flush=True)
p=pd.DataFrame(out,columns=['idx','phylop100','phylop100_max']).set_index('idx')
p.to_parquet('phylop.parquet'); print(p.describe())
