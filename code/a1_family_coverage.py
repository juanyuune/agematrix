# a1 (post hoc): greedy Pfam family cover of each label group; writes code/a1_family_coverage.csv.
# Run from the repository root of the project folder (paths are relative: fasta/model_ready_dataset_v6.csv, domains/uniprot_pfam.tsv).
import pandas as pd
d=pd.read_csv('fasta/model_ready_dataset_v6.csv',keep_default_na=False)
pf=pd.read_csv('domains/uniprot_pfam.tsv',sep='\t',keep_default_na=False)
m={r.Entry:set(x for x in r.Pfam.split(';') if x) for r in pf.itertuples()}
d['pf']=[m.get(a) or m.get(b) or set() for a,b in zip(d.uniprot_accession,d.uniprot_current)]
lab=d[d.group.isin(['Class A','Class B','Overlap'])].copy()
def cover(sub):
    sets=dict(zip(sub.uniprot_accession,sub.pf)); n=len(sets)
    left={a for a,s in sets.items() if s}; has=len(left); out=[]
    fam=set().union(*sets.values())
    while left:
        best=max(fam,key=lambda f:sum(1 for a in left if f in sets[a]))
        hit={a for a in left if best in sets[a]}
        left-=hit; out.append((best,len(hit),has-len(left)))
    return n,has,out
rows=[]
G=[('Class A',lab[lab.group=='Class A']),('Class B',lab[lab.group=='Class B']),('Overlap',lab[lab.group=='Overlap']),('ECM (B+Overlap)',lab[lab.group!='Class A'])]
for name,sub in G:
    n,has,out=cover(sub)
    k=lambda p:next((i+1 for i,(f,h,c) in enumerate(out) if c>=p*has),None)
    print(name,'n',n,'with Pfam',has,'| families for 50%:',k(.5),'80%:',k(.8),'all:',len(out),'| top5',[(f,h) for f,h,c in out[:5]])
    rows+=[(name,i+1,f,h,c,round(c/has,3)) for i,(f,h,c) in enumerate(out)]
pd.DataFrame(rows,columns=['group','rank','pfam','newly_covered','cumulative','cum_frac']).to_csv('code/a1_family_coverage.csv',index=False)
