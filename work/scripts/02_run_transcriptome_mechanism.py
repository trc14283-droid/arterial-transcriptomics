from __future__ import annotations

import itertools, json
from pathlib import Path
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import rdata
import seaborn as sns
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from analysis_core import bh_fdr, collapse_duplicate_symbols, collapse_probes, dersimonian_laird, fit_ols_matrix, parse_platform_table, parse_series_matrix, score_modules

ROOT=Path(__file__).resolve().parents[2]; RAW=ROOT/'work/data/raw'; INT=ROOT/'work/data/intermediate'
TAB=ROOT/'outputs/tables'; FIG=ROOT/'outputs/figures'; REP=ROOT/'outputs/reports'
LABEL={
 'contractile_vsmc':'Contractile VSMC','modulated_synthetic_vsmc':'Modulated/synthetic VSMC','core_matrisome':'Core matrisome',
 'collagens':'Collagens','collagen_synthesis_organization':'Collagen synthesis & organization','collagen_degradation':'Collagen degradation',
 'matrix_proteases':'Matrix proteases','ecm_regulators':'ECM regulators','vascular_inflammation':'Vascular inflammation',
 'elastic_fiber_integrity':'Elastic fiber integrity','wall_expansion_proxy':'Wall expansion proxy'}
CUR={
 'contractile_vsmc':'ACTA2 MYH11 TAGLN CNN1 SMTN MYLK LMOD1 CALD1 TPM2 DES SORBS2 PDLIM3'.split(),
 'modulated_synthetic_vsmc':'KLF4 VIM FN1 LGALS3 SPP1 PDGFRB COL1A1 COL1A2 COL3A1 MMP2 MMP9 VCAN'.split(),
 'collagen_synthesis_organization':'COL1A1 COL1A2 COL3A1 COL5A1 COL5A2 COL6A1 COL6A2 COL6A3 P4HA1 P4HA2 PLOD1 PLOD2 LOX LOXL1 SERPINH1'.split(),
 'collagen_degradation':'MMP1 MMP2 MMP3 MMP8 MMP9 MMP10 MMP12 MMP13 MMP14 CTSB CTSK CTSL ADAMTS2 ADAMTS4 ADAMTS5 ADAMTS14'.split(),
 'matrix_proteases':'MMP1 MMP2 MMP3 MMP8 MMP9 MMP12 MMP13 MMP14 ADAM10 ADAM17 ADAMTS4 ADAMTS5 CTSB CTSK CTSL'.split(),
 'vascular_inflammation':'IL1B IL6 TNF CCL2 CXCL8 NFKB1 RELA ICAM1 VCAM1 CD68 LST1 TYROBP'.split(),
 'elastic_fiber_integrity':'ELN FBN1 FBLN5 EFEMP2 MFAP4 LOX LOXL1 LTBP4 EMILIN1'.split()}

def matrisome():
 h=rdata.read_rda(RAW/'matrisome.list.rda')['matrisome.list']['human'].copy(); h.columns=map(str,h.columns); h.gene=h.gene.astype(str).str.upper()
 return h.drop_duplicates(['gene','family'])

def sample_meta(acc, md, samples):
 m=pd.DataFrame({'sample':md['!Sample_geo_accession'][0],'title':md['!Sample_title'][0],'source':md['!Sample_source_name_ch1'][0]}).set_index('sample')
 if acc=='GSE57691':
  m['group']=np.where(m.title.str.contains('AAA',case=False),1,np.where(m.title.str.contains('Donor',case=False),0,np.nan)); m['tissue']='abdominal aorta'; m['sex']='NA'
  m['group_label']=m.group.map({1:'AAA',0:'Donor control'})
 else:
  m['group']=np.where(m.source.str.contains('Control',case=False),0,1); m['group_label']=m.group.map({1:'Atherosclerosis',0:'Control artery'})
  m['tissue']=m.source.str.extract(r'(?i)(carotid|femoral|infra-popliteal)',expand=False).str.lower()
  rows=md.get('!Sample_characteristics_ch1',[]); sex=next((r for r in rows if any(str(x).lower().startswith('gender:') for x in r)),None)
  m['sex']=[str(x).split(':',1)[-1].strip().lower() for x in sex] if sex else 'unknown'
 return m.reindex(samples)

def load_cohort(acc,mfile,pfile,gcol):
 p,md=parse_series_matrix(RAW/mfile); ann=parse_platform_table(RAW/pfile,gcol); e=collapse_probes(p,ann)
 meta=sample_meta(acc,md,list(e.columns)); meta=meta[meta.group.notna()]; e=e.loc[:,meta.index].T; e=e.loc[:,e.notna().mean()>=.95].fillna(e.median())
 x=pd.DataFrame({'int':1.,'group':meta.group.astype(float)},index=meta.index)
 d=pd.get_dummies(meta[['tissue','sex']].astype(str),drop_first=True,dtype=float); x=pd.concat([x,d.loc[:,d.nunique()>1]],axis=1)
 de=fit_ols_matrix(e.to_numpy(),x.to_numpy(),1); de.insert(0,'gene',e.columns); de['cohort']=acc
 return {'accession':acc,'expression':e,'meta':meta,'design':x.to_numpy(),'de':de}

def modules(h,universe):
 out={k:sorted(set(v)&universe) for k,v in CUR.items()}
 out['core_matrisome']=sorted(set(h.loc[h.category.eq('Core matrisome'),'gene'])&universe)
 out['collagens']=sorted(set(h.loc[h.family.eq('Collagens'),'gene'])&universe)
 out['ecm_regulators']=sorted(set(h.loc[h.family.eq('ECM Regulators'),'gene'])&universe)
 return out

def analyze_modules(c,mods):
 s,cov=score_modules(c['expression'],mods,2)
 need=['collagen_degradation','vascular_inflammation','contractile_vsmc','elastic_fiber_integrity']
 if all(x in s for x in need): s['wall_expansion_proxy']=(s[need[0]]+s[need[1]]-s[need[2]]-s[need[3]])/4; cov.loc['wall_expansion_proxy']=[4,4,';'.join(need)]
 eff=fit_ols_matrix(s.to_numpy(),c['design'],1); eff.insert(0,'module',s.columns); eff['cohort']=c['accession']; eff['label']=eff.module.map(LABEL)
 de=c['de'].set_index('gene'); rows=[]
 for name,genes in mods.items():
  inside=de.loc[de.index.intersection(genes),'t'].dropna().to_numpy(); outside=de.loc[~de.index.isin(genes),'t'].dropna().to_numpy()
  if len(inside)<2: continue
  u,p=stats.mannwhitneyu(inside,outside); rows.append({'cohort':c['accession'],'module':name,'overlap_n':len(inside),'mean_t':inside.mean(),'rank_biserial':2*u/(len(inside)*len(outside))-1,'pvalue':p})
 en=pd.DataFrame(rows); en['fdr']=bh_fdr(en.pvalue.to_numpy()); cov=cov.reset_index(); cov['cohort']=c['accession']
 return s,cov,eff,en

def meta(frames,key):
 fs=[f.set_index(key) for f in frames]; common=sorted(set.intersection(*(set(f.index) for f in fs))); rows=[]
 for k in common:
  effects=np.array([f.loc[k,'standardized_beta'] for f in fs],float); ses=np.array([f.loc[k,'standardized_se'] for f in fs],float)
  rows.append({key:k,**dersimonian_laird(effects,ses),'direction_concordant':bool(np.all(effects>0) or np.all(effects<0)),'effect_1':effects[0],'effect_2':effects[1]})
 out=pd.DataFrame(rows); out['fdr']=bh_fdr(out.pvalue.to_numpy()); return out.sort_values(['fdr','pvalue'])

def correlations(cohorts,scores):
 rows=[]
 for c in cohorts:
  s=scores[c['accession']]
  for a,b in itertools.combinations(s.columns,2):
   r,p=stats.spearmanr(s[a],s[b]); rows.append({'cohort':c['accession'],'source':a,'target':b,'r':r,'pvalue':p,'n':len(s)})
 detail=pd.DataFrame(rows); pooled=[]
 for (a,b),g in detail.groupby(['source','target']):
  if len(g)==2 and np.all(np.sign(g.r)==np.sign(g.r.iloc[0])):
   w=np.maximum(g.n.to_numpy()-3,1); r=float(np.tanh(np.average(np.arctanh(np.clip(g.r,-.999,.999)),weights=w)))
   pooled.append({'source':a,'target':b,'pooled_r':r,'cohort_detail':'; '.join(f'{x.cohort}: r={x.r:.2f}' for x in g.itertuples())})
 return detail,pd.DataFrame(pooled)

def network(pool):
 rows=[]
 for x in pool.itertuples():
  if abs(x.pooled_r)>=.25: rows.append({'source':x.source,'target':x.target,'sign':'positive' if x.pooled_r>0 else 'negative','weight':abs(x.pooled_r),'evidence_type':'measured cross-cohort association','evidence_detail':x.cohort_detail})
 curated=[('contractile_vsmc','modulated_synthetic_vsmc','negative','VSMC phenotypic modulation'),('contractile_vsmc','wall_expansion_proxy','negative','Loss of medial contractile identity'),('modulated_synthetic_vsmc','collagen_synthesis_organization','positive','Matrix-producing modulated VSMC state'),('vascular_inflammation','collagen_degradation','positive','Inflammation-linked protease activation'),('collagen_degradation','wall_expansion_proxy','positive','Structural collagen turnover and wall weakening'),('elastic_fiber_integrity','wall_expansion_proxy','negative','Elastic-fiber integrity opposes dilation')]
 rows += [{'source':a,'target':b,'sign':s,'weight':.6,'evidence_type':'curated mechanistic hypothesis','evidence_detail':d} for a,b,s,d in curated]
 ed=pd.DataFrame(rows); ns=sorted(set(ed.source)|set(ed.target)); no=pd.DataFrame({'node':ns,'label':[LABEL.get(n,n) for n in ns],'node_type':'transcriptomic module'})
 return no,ed

def gtex_table(h):
 g=pd.read_csv(RAW/'GTEx_v8_gene_median_tpm.gct.gz',sep='\t',skiprows=2); cols=['Artery - Aorta','Artery - Coronary','Artery - Tibial']
 out=g[['Name','Description',*cols]].rename(columns={'Name':'ensembl_id','Description':'gene'}); out.gene=out.gene.astype(str).str.upper()
 return out.merge(h.drop_duplicates('gene')[['gene','category','family']],on='gene',how='left')

def figures(cs,me,gm,mm,nodes,edges,gtex):
 sns.set_theme(style='whitegrid',context='talk')
 fig,ax=plt.subplots(1,3,figsize=(16,5)); cnt=pd.concat([c['meta'].group_label.value_counts().rename_axis('group').reset_index(name='n').assign(cohort=c['accession']) for c in cs]); sns.barplot(cnt,x='cohort',y='n',hue='group',ax=ax[0],palette='colorblind'); ax[0].set_title('Cohort sample counts')
 for a,c in zip(ax[1:],cs):
  e=c['expression']; top=e.var().nlargest(min(1000,e.shape[1])).index; pc=PCA(2).fit_transform(StandardScaler().fit_transform(e[top])); q=pd.DataFrame({'PC1':pc[:,0],'PC2':pc[:,1],'group':c['meta'].group_label.values}); sns.scatterplot(q,x='PC1',y='PC2',hue='group',ax=a,palette='colorblind',s=50); a.set_title(c['accession']+' PCA')
 fig.tight_layout(); fig.savefig(FIG/'figure1_study_design_qc.png',dpi=300); plt.close(fig)
 fig,ax=plt.subplots(1,2,figsize=(14,6))
 for a,c in zip(ax,cs):
  d=c['de']; a.scatter(d.standardized_beta,-np.log10(d.pvalue.clip(1e-300)),c=np.where(d.fdr<.05,'#C44E52','#BBBBBB'),s=7); a.axvline(0,c='k'); a.set(title=c['accession'],xlabel='Standardized effect',ylabel='-log10(p)')
 fig.tight_layout(); fig.savefig(FIG/'figure2_differential_expression.png',dpi=300); plt.close(fig)
 heat=me.pivot(index='label',columns='cohort',values='standardized_beta'); fig,ax=plt.subplots(figsize=(8,8)); sns.heatmap(heat,cmap='vlag',center=0,annot=True,fmt='.2f',ax=ax); ax.set_title('ECM and VSMC module shifts'); fig.tight_layout(); fig.savefig(FIG/'figure3_ecm_smc_modules.png',dpi=300); plt.close(fig)
 key='ACTA2 MYH11 TAGLN CNN1 COL1A1 COL1A2 COL3A1 ELN FBLN5 LOX MMP2 MMP9 MMP12 CTSK'.split(); fig,ax=plt.subplots(1,2,figsize=(15,7)); sns.heatmap(gm.set_index('gene').reindex(key)[['effect_1','effect_2']].rename(columns={'effect_1':'AAA','effect_2':'Atherosclerosis'}),cmap='vlag',center=0,annot=True,fmt='.2f',ax=ax[0]); cols=[c for c in gtex if c.startswith('Artery -')]; gt=collapse_duplicate_symbols(gtex,'gene',cols).reindex(key); sns.heatmap(np.log2(gt[cols].astype(float)+1),cmap='crest',annot=True,fmt='.1f',ax=ax[1]); ax[0].set_title('Key remodeling genes'); ax[1].set_title('GTEx v8 normal artery context'); fig.tight_layout(); fig.savefig(FIG/'figure4_collagen_remodeling.png',dpi=300); plt.close(fig)
 q=mm.sort_values('effect'); fig,ax=plt.subplots(figsize=(9,8)); y=np.arange(len(q)); ax.errorbar(q.effect,y,xerr=1.96*q.se,fmt='o'); ax.axvline(0,c='k'); ax.set_yticks(y,[LABEL.get(x,x) for x in q.module]); ax.set_xlabel('Random-effects standardized effect (95% CI)'); fig.tight_layout(); fig.savefig(FIG/'figure5_cross_cohort_meta_analysis.png',dpi=300); plt.close(fig)
 G=nx.DiGraph(); [G.add_node(x.node) for x in nodes.itertuples()]
 for x in edges.itertuples():
  if not G.has_edge(x.source,x.target): G.add_edge(x.source,x.target,sign=x.sign)
 pos=nx.spring_layout(G,seed=17,k=1.1); fig,ax=plt.subplots(figsize=(14,10)); nx.draw_networkx_nodes(G,pos,node_size=2600,node_color=['#2A9D8F' if n=='contractile_vsmc' else '#E76F51' if n=='wall_expansion_proxy' else '#E9C46A' if 'collagen' in n else '#6C8EBF' for n in G],ax=ax)
 for sign,color in [('positive','#B23A48'),('negative','#287271')]: nx.draw_networkx_edges(G,pos,edgelist=[(u,v) for u,v,d in G.edges(data=True) if d['sign']==sign],edge_color=color,width=2.2,arrowsize=20,ax=ax)
 nx.draw_networkx_labels(G,pos,{n:LABEL.get(n,n) for n in G},font_size=9,ax=ax); ax.axis('off'); ax.set_title('Evidence-coded VSMC-ECM remodeling network'); fig.tight_layout(); fig.savefig(FIG/'figure6_mechanism_network.png',dpi=300); plt.close(fig)

def main():
 [p.mkdir(parents=True,exist_ok=True) for p in [INT,TAB,FIG,REP]]; h=matrisome()
 cs=[load_cohort('GSE57691','GSE57691_series_matrix.txt.gz','GPL10558.annot.gz','Gene symbol'),load_cohort('GSE100927','GSE100927_series_matrix.txt.gz','GPL17077_platform.txt','GENE_SYMBOL')]
 mods=modules(h,set.intersection(*(set(c['expression'].columns) for c in cs))); scores={}; covs=[]; mes=[]; ens=[]
 for c in cs:
  s,cov,me,en=analyze_modules(c,mods); scores[c['accession']]=s; covs.append(cov); mes.append(me); ens.append(en); c['expression'].to_pickle(INT/f"{c['accession']}_gene_expression.pkl"); c['meta'].to_csv(INT/f"{c['accession']}_sample_metadata.csv")
 me=pd.concat(mes); en=pd.concat(ens); cov=pd.concat(covs); gm=meta([c['de'] for c in cs],'gene'); mm=meta(mes,'module'); cd,cp=correlations(cs,scores); nodes,edges=network(cp); gt=gtex_table(h)
 with pd.ExcelWriter(TAB/'differential_expression.xlsx',engine='openpyxl') as w:
  cs[0]['de'].sort_values('fdr').to_excel(w,sheet_name='GSE57691_AAA',index=False); cs[1]['de'].sort_values('fdr').to_excel(w,sheet_name='GSE100927_AS',index=False); pd.concat([c['meta'].reset_index().assign(cohort=c['accession']) for c in cs]).to_excel(w,sheet_name='Sample metadata',index=False)
 with pd.ExcelWriter(TAB/'module_enrichment.xlsx',engine='openpyxl') as w:
  me.to_excel(w,sheet_name='Module effects',index=False); en.to_excel(w,sheet_name='Rank enrichment',index=False); cov.to_excel(w,sheet_name='Module coverage',index=False); gt.to_excel(w,sheet_name='GTEx artery reference',index=False); h.to_excel(w,sheet_name='Matrisome annotations',index=False)
  for acc,s in scores.items(): s.reset_index(names='sample').to_excel(w,sheet_name='Scores '+acc,index=False)
 with pd.ExcelWriter(TAB/'meta_analysis_and_network.xlsx',engine='openpyxl') as w:
  gm.to_excel(w,sheet_name='Gene meta-analysis',index=False); mm.to_excel(w,sheet_name='Module meta-analysis',index=False); cd.to_excel(w,sheet_name='Module correlations',index=False); cp.to_excel(w,sheet_name='Pooled correlations',index=False); nodes.to_excel(w,sheet_name='Network nodes',index=False); edges.to_excel(w,sheet_name='Network edges',index=False)
 figures(cs,me,gm,mm,nodes,edges,gt)
 lines=['# Mechanism evidence ledger','','GEO platforms were analyzed independently; standardized effects were synthesized only after within-cohort modeling. GTEx medians provide normal-artery context and were not used as exchangeable controls.','','## Cross-disease module evidence','']+[f"- {LABEL.get(x.module,x.module)}: effect {x.effect:.3f}, SE {x.se:.3f}, FDR {x.fdr:.3g}, I2 {x.i2:.1f}%." for x in mm.head(8).itertuples()]+['','## Limitations','','Bulk tissue cannot distinguish smooth-muscle-cell depletion from cell-state modulation. The wall-expansion score is a transcriptomic proxy, not a measured diameter or biomechanical endpoint. Measured edges require same-direction correlations in both cohorts; curated edges are labeled hypotheses. The network does not establish causality.']
 (REP/'mechanism_evidence.md').write_text('\n'.join(lines),encoding='utf-8')
 p=ROOT/'work/dashboard/state.json'; state=json.loads(p.read_text(encoding='utf-8')); state['progress']=72; state['steps'] += [{'name':'Differential expression and modules','desc':'Within-cohort modeling, BH correction, ECM/VSMC scoring, and cross-disease synthesis completed.'},{'name':'Mechanism network','desc':'Measured associations and curated hypotheses are evidence-coded separately.'}]; p.write_text(json.dumps(state,ensure_ascii=False,indent=2),encoding='utf-8')

if __name__=='__main__': main()

