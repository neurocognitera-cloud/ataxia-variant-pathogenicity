import pandas as pd, sys, subprocess, io
df=pd.read_parquet('clinvar_raw.parquet')
reg={}
for g,s in df.groupby('gene'): reg.setdefault(s.chrom.iloc[0],[]).append((int(s.pos.min())-10,int(s.pos.max())+10,g))
p=subprocess.Popen("curl -s https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz | zcat",shell=True,stdout=subprocess.PIPE,text=True)
out=[]
for l in p.stdout:
    if l[0]=='#': continue
    c=l.rstrip('\n').split('\t')
    rs=reg.get(c[0])
    if not rs: continue
    pos=int(c[1])
    for a,b,g in rs:
        if a<=pos<=b: out.append((c[0],pos,c[2],c[3],g,c[5],c[6],c[7],float(c[8]),c[9])); break
am=pd.DataFrame(out,columns='chrom pos ref alt gene uniprot_id transcript_id protein_variant am_pathogenicity am_class'.split())
am.to_parquet('alphamissense_genes.parquet'); print(len(am)); print(am.gene.value_counts().head())
