import pysam, pandas as pd, sys
from concurrent.futures import ThreadPoolExecutor
df=pd.read_parquet('clinvar_raw.parquet')
keys=set(zip(df.chrom,df.pos,df.ref,df.alt))
F=['AC_joint','AN_joint','AF_joint','nhomalt_joint','AF_grpmax_joint','grpmax_joint','fafmax_faf95_max_joint','AF_joint_afr','AF_joint_amr','AF_joint_nfe','AF_joint_eas','AF_joint_sas']
def one(g):
    s=df[df.gene==g]; ch=s.chrom.iloc[0]; a=int(s.pos.min())-1000; b=int(s.pos.max())+1000
    v=pysam.VariantFile(f'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites.{ch}.vcf.bgz')
    hit=[];common=[]
    for r in v.fetch(ch,a,b):
        for i,alt in enumerate(r.alts or []):
            def val(k):
                x=r.info.get(k)
                if isinstance(x,tuple): x=x[i] if i<len(x) else None
                return x
            af=val('AF_joint')
            k=(ch,r.pos,r.ref,alt)
            rec=None
            if k in keys or (af is not None and af>=0.001):
                rec=dict(chrom=ch,pos=r.pos,ref=r.ref,alt=alt,gene=g,filters=';'.join(r.filter.keys()),**{f:val(f) for f in F})
            if rec is None: continue
            (hit if k in keys else common).append(rec)
            if k in keys and af is not None and af>=0.001: common.append(rec)
    print(g,len(hit),len(common),flush=True)
    return hit,common
with ThreadPoolExecutor(6) as ex: res=list(ex.map(one,sorted(df.gene.unique())))
pd.DataFrame([x for h,c in res for x in h]).to_parquet('gnomad_hits.parquet')
pd.DataFrame([x for h,c in res for x in c]).to_parquet('gnomad_common.parquet')
