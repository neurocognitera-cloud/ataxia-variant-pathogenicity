import pandas as pd, numpy as np, re
cv=pd.read_parquet('clinvar_raw.parquet'); ph=pd.read_parquet('phylop.parquet')
cv=cv.join(ph)
gh=pd.read_parquet('gnomad_hits.parquet').drop(columns=['gene']).drop_duplicates(['chrom','pos','ref','alt'])
am=pd.read_parquet('alphamissense_genes.parquet').drop(columns=['gene']).drop_duplicates(['chrom','pos','ref','alt'])
d=cv.merge(gh,on=['chrom','pos','ref','alt'],how='left').merge(am,on=['chrom','pos','ref','alt'],how='left')
def lab(s):
    s=s.lower()
    if 'conflicting' in s: return 'conflitante'
    if s.startswith('pathogenic') or s.startswith('likely_pathogenic'): return 'patogenica'
    if s.startswith('benign') or s.startswith('likely_benign'): return 'benigna'
    if s.startswith('uncertain'): return 'incerta'
    return 'outra'
d['classe']=d.clnsig.map(lab)
def stars(r):
    r=r.lower()
    if 'practice_guideline' in r: return 4
    if 'expert_panel' in r: return 3
    if 'multiple_submitters' in r and 'no_conflicts' in r: return 2
    if 'single_submitter' in r or 'conflicting' in r: return 1
    return 0
d['estrelas_revisao']=d.revstat.map(stars)
SEV=['frameshift_variant','nonsense','stop_gained','splice_donor_variant','splice_acceptor_variant','initiator_codon_variant','start_lost','stop_lost','inframe_deletion','inframe_insertion','inframe_indel','missense_variant','splice_region_variant','synonymous_variant','5_prime_UTR_variant','3_prime_UTR_variant','intron_variant','non-coding_transcript_variant','genic_upstream_transcript_variant','genic_downstream_transcript_variant','no_sequence_alteration']
NORM={'nonsense':'stop_gained','initiator_codon_variant':'start_lost'}
def cons(mc):
    t=[x.split('|')[1] for x in mc.split(',') if '|' in x]
    if not t: return 'desconhecida'
    t=sorted(t,key=lambda x: SEV.index(x) if x in SEV else 99)
    return NORM.get(t[0],t[0])
d['consequencia']=d.mc.map(cons)
TRUNC={'frameshift_variant','stop_gained','splice_donor_variant','splice_acceptor_variant','start_lost'}
d['corta_proteina']=d.consequencia.isin(TRUNC).astype(int)
d['presente_no_gnomad']=d.AF_joint.notna().astype(int)
for c in ['AF_joint','AC_joint','nhomalt_joint','AF_grpmax_joint','fafmax_faf95_max_joint','AF_joint_afr','AF_joint_amr','AF_joint_nfe','AF_joint_eas','AF_joint_sas']:
    d[c]=pd.to_numeric(d[c],errors='coerce')
# protein
m=d.protein_variant.fillna('').str.extract(r'^([A-Z])(\d+)([A-Z])$')
d['aa_ref']=m[0]; d['aa_pos']=pd.to_numeric(m[1]); d['aa_alt']=m[2]
plen=am.assign(p=am.protein_variant.str[1:-1].astype(int)).groupby('uniprot_id').p.max()
d['tamanho_proteina']=d.uniprot_id.map(plen)
d['posicao_relativa']=d.aa_pos/d.tamanho_proteina
# Grantham
G="""A R 112|A N 111|A D 126|A C 195|A Q 91|A E 107|A G 60|A H 86|A I 94|A L 96|A K 106|A M 84|A F 113|A P 27|A S 99|A T 58|A W 148|A Y 112|A V 64|R N 86|R D 96|R C 180|R Q 43|R E 54|R G 125|R H 29|R I 97|R L 102|R K 26|R M 91|R F 97|R P 103|R S 110|R T 71|R W 101|R Y 77|R V 96|N D 23|N C 139|N Q 46|N E 42|N G 80|N H 68|N I 149|N L 153|N K 94|N M 142|N F 158|N P 91|N S 46|N T 65|N W 174|N Y 143|N V 133|D C 154|D Q 61|D E 45|D G 94|D H 81|D I 168|D L 172|D K 101|D M 160|D F 177|D P 108|D S 65|D T 85|D W 181|D Y 160|D V 152|C Q 154|C E 170|C G 159|C H 174|C I 198|C L 198|C K 202|C M 196|C F 205|C P 169|C S 112|C T 149|C W 215|C Y 194|C V 192|Q E 29|Q G 87|Q H 24|Q I 109|Q L 113|Q K 53|Q M 101|Q F 116|Q P 76|Q S 68|Q T 42|Q W 130|Q Y 99|Q V 96|E G 98|E H 40|E I 134|E L 138|E K 56|E M 126|E F 140|E P 93|E S 80|E T 65|E W 152|E Y 122|E V 121|G H 98|G I 135|G L 138|G K 127|G M 127|G F 153|G P 42|G S 56|G T 59|G W 184|G Y 147|G V 109|H I 94|H L 99|H K 32|H M 87|H F 100|H P 77|H S 89|H T 47|H W 115|H Y 83|H V 84|I L 5|I K 102|I M 10|I F 21|I P 95|I S 142|I T 89|I W 61|I Y 33|I V 29|L K 107|L M 15|L F 22|L P 98|L S 145|L T 92|L W 61|L Y 36|L V 32|K M 95|K F 102|K P 103|K S 121|K T 78|K W 110|K Y 85|K V 97|M F 28|M P 87|M S 135|M T 81|M W 67|M Y 36|M V 21|F P 114|F S 155|F T 103|F W 40|F Y 22|F V 50|P S 74|P T 38|P W 147|P Y 110|P V 68|S T 58|S W 177|S Y 144|S V 124|T W 128|T Y 92|T V 69|W Y 37|W V 88|Y V 55"""
gd={}
for e in G.split('|'):
    a,b,v=e.split(); gd[(a,b)]=gd[(b,a)]=int(v)
d['grantham']=[gd.get((a,b)) if isinstance(a,str) else np.nan for a,b in zip(d.aa_ref,d.aa_alt)]
KD=dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
d['delta_hidrofobicidade']=[KD[b]-KD[a] if isinstance(a,str) else np.nan for a,b in zip(d.aa_ref,d.aa_alt)]
HER=dict(CACNA1A='AD',ITPR1='AD',AFG3L2='AD',SPTBN2='AD',PRKCG='AD',ELOVL4='AD',KCND3='AD',FGF14='AD',TGM6='AD',KCNC3='AD',TTBK2='AD',ELOVL5='AD',STUB1='AD/AR',
 SACS='AR',SYNE1='AR',SPG7='AR',SETX='AR/AD',PNPLA6='AR',ANO10='AR',COQ8A='AR',TTPA='AR',CAPN1='AR',SNX14='AR',APTX='AR',GRID2='AR/AD',FXN='AR',CWF19L1='AR',POLG='AR/AD',
 ATXN1='AD',ATXN2='AD',ATXN3='AD',ATXN7='AD',TBP='AD',PPP2R2B='AD',ATXN10='AD',RFC1='AR',ATM='AR')
d['heranca']=d.gene.map(HER)
d['variante_id']=d.chrom+'-'+d.pos.astype(str)+'-'+d.ref+'-'+d.alt
cols=['variante_id','clinvar_id','gene','grupo','heranca','chrom','pos','ref','alt','vtype','hgvs','clnsig','classe','revstat','estrelas_revisao',
 'consequencia','corta_proteina','protein_variant','aa_ref','aa_pos','aa_alt','tamanho_proteina','posicao_relativa','grantham','delta_hidrofobicidade',
 'presente_no_gnomad','AF_joint','AC_joint','nhomalt_joint','AF_grpmax_joint','grpmax_joint','fafmax_faf95_max_joint','AF_joint_afr','AF_joint_amr','AF_joint_nfe','AF_joint_eas','AF_joint_sas','filters',
 'phylop100','phylop100_max','am_pathogenicity','am_class','uniprot_id','transcript_id']
d=d[cols].rename(columns={'vtype':'tipo_variante','hgvs':'hgvs_genomico','clnsig':'clinvar_classificacao_original','revstat':'clinvar_status_revisao','filters':'gnomad_filtros','protein_variant':'troca_aminoacido'})
d.to_csv('variantes_ataxia_clinvar.csv',index=False)
print(d.shape); print(d.groupby(['grupo','classe']).size().unstack(fill_value=0))
print((d[d.grupo=='principal'].groupby(['consequencia','classe']).size().unstack(fill_value=0)).sort_values('patogenica',ascending=False).head(12))
mis=d[(d.grupo=='principal')&(d.consequencia=='missense_variant')]
print('missense principal', mis.classe.value_counts().to_dict(), 'AM coverage', mis.am_pathogenicity.notna().mean().round(3), 'phylop cov', d.phylop100.notna().mean().round(3), 'in gnomad', d.presente_no_gnomad.mean().round(3))
