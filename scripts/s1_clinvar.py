import gzip, pandas as pd, sys
CORE="CACNA1A SACS POLG SYNE1 SPG7 SETX PNPLA6 ANO10 COQ8A TTPA ITPR1 AFG3L2 SPTBN2 PRKCG CAPN1 SNX14 APTX ELOVL4 KCND3 STUB1 GRID2 FGF14 FXN TGM6 KCNC3 TTBK2 CWF19L1 ELOVL5".split()
REPEAT="ATXN1 ATXN2 ATXN3 ATXN7 TBP RFC1 PPP2R2B ATXN10".split()
EXTRA=["ATM"]
G=set(CORE+REPEAT+EXTRA)
rows=[]
with gzip.open(sys.argv[1],'rt') as f:
    for l in f:
        if l[0]=='#': continue
        c=l.rstrip('\n').split('\t')
        info=dict(kv.split('=',1) for kv in c[7].split(';') if '=' in kv)
        gi=info.get('GENEINFO','')
        genes=[x.split(':')[0] for x in gi.split('|') if x]
        if len(genes)!=1 or genes[0] not in G: continue
        g=genes[0]
        rows.append(dict(gene=g, chrom='chr'+c[0], pos=int(c[1]), ref=c[3], alt=c[4], clinvar_id=c[2],
            clnsig=info.get('CLNSIG',''), revstat=info.get('CLNREVSTAT',''), mc=info.get('MC',''),
            vtype=info.get('CLNVC',''), hgvs=info.get('CLNHGVS',''), origin=info.get('ORIGIN','')))
df=pd.DataFrame(rows)
df['grupo']=df.gene.map(lambda g:'principal' if g in CORE else ('repeticao' if g in REPEAT else 'ATM_separado'))
df.to_parquet('work/clinvar_raw.parquet')
print(len(df)); print(df.clnsig.value_counts().head(15)); print(df.vtype.value_counts())
