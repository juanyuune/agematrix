"""Build the external test sets (E_matched, E_all) as specified in docs/PROTOCOL_external_test.md.
Run from the folder that holds model_ready_dataset_v6.csv, with external/ containing:
  human_reviewed.tsv        UniProt reviewed human proteome (release 2026_04), fields accession, gene_primary, length, sequence, ft_signal, cc_subcellular_location
  ext_labeled_groups.csv    accession, group for the external labeled proteins (build_labels.py output) after listing by label
  ext_after_filter.fasta    output of cd-hit-2d -i train634.fasta -i2 ext_labeled.fasta -c 0.4 -n 2 -g 1 -d 0
Needs cd-hit on the PATH. This is the code as it was run on 15 December 2026, saved here as a record.
"""
import pandas as pd, numpy as np, subprocess, hashlib
ds=pd.read_csv('model_ready_dataset_v6.csv'); tr=ds[ds.group!='Unlabeled']
t=(tr[tr.group=='Class A'].signal_peptide=='Yes').mean()
u=pd.read_csv('external/human_reviewed.tsv',sep='\t').rename(columns={'Entry':'uniprot_accession'})
u['sp']=u['Signal peptide'].notna()
chk=ds.merge(u[['uniprot_accession','sp']],on='uniprot_accession')
print('SP check on Olink:',len(chk),'rows; disagree:',int(((chk.signal_peptide=='Yes')!=chk.sp).sum()))
g=pd.read_csv('external/ext_labeled_groups.csv')
k=[l[1:].split()[0] for l in open('external/ext_after_filter.fasta') if l.startswith('>')]
e=g[g.uniprot_accession.isin(k)].merge(u[['uniprot_accession','Sequence','sp']],on='uniprot_accession').sort_values('uniprot_accession')
A=e[e.group=='Class A']; ny=int(A.sp.sum()); nn=len(A)-ny
print('external Class A',len(A),'SP fraction',round(ny/len(A),3),'target',round(t,4))
rng=np.random.default_rng(0)
if ny/len(A)<t:
    ky=A[A.sp]; kn=A[~A.sp].iloc[np.sort(rng.choice(nn,int(round(ny*(1-t)/t)),replace=False))]
else:
    kn=A[~A.sp]; ky=A[A.sp].iloc[np.sort(rng.choice(ny,int(round(nn*t/(1-t))),replace=False))]
em=pd.concat([ky,kn,e[e.group!='Class A']]).sort_values('uniprot_accession')
def run(df,name):
    df[['uniprot_accession','group','sp']].to_csv(f'external/{name}_members.csv',index=False)
    open(f'external/{name}.fasta','w').write(''.join('>%s\n%s\n'%(a,s) for a,s in zip(df.uniprot_accession,df.Sequence)))
    subprocess.run(['cd-hit','-i',f'external/{name}.fasta','-o',f'external/{name}_c40','-c','0.4','-n','2','-g','1','-d','0'],stdout=subprocess.DEVNULL,check=True)
    cl={};cid=-1
    for l in open(f'external/{name}_c40.clstr'):
        if l.startswith('>Cluster'): cid=int(l.split()[1])
        else: cl[l.split('>')[1].split('...')[0]]=cid
    df=df.assign(cluster=df.uniprot_accession.map(cl)); df[['uniprot_accession','group','sp','cluster']].to_csv(f'external/{name}_clusters.csv',index=False)
    print('\n==',name,'proteins',len(df),'clusters',df.cluster.nunique())
    print(df.groupby('group').agg(n=('sp','size'),sp_fraction=('sp','mean'),clusters=('cluster','nunique')).round(3))
    print(hashlib.sha256(open(f'external/{name}_clusters.csv','rb').read()).hexdigest())
run(em,'E_matched'); run(e,'E_all')
