"""Compare bovine MCU-EMRE AlphaFold 3 models with human PDB 6O5B via C-alpha superposition."""
from pathlib import Path
import sys,itertools,json,csv
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'python_deps'))
from Bio.PDB import MMCIFParser
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
parser=MMCIFParser(QUIET=True)
human=parser.get_structure('human',ROOT/'public_sources/6O5B.cif')[0]
contact_positions=json.loads((ROOT/'interface_mapping_summary.json').read_text())['unique_bovine_emre_contact_positions_5A']
hm=['A','C','E','G']; he=['B','D','F','H']
def xyz(chain,positions): return np.asarray([chain[i]['CA'].coord for i in positions])
def fit(m,t):
 cm=m.mean(0);ct=t.mean(0);u,s,v=np.linalg.svd((m-cm).T@(t-ct)); d=np.ones(3);d[-1]=np.linalg.det(u@v);r=(u*d)@v;trans=ct-cm@r
 return float(np.sqrt(np.mean(np.sum((m@r+trans-t)**2,axis=1)))),r,trans
rows=[]
for folder in sorted((ROOT/'alphafold_models').glob('reference_seed*')):
 for f in sorted(folder.glob('*_model_*.cif')):
  model=parser.get_structure('bovine',f)[0]
  pm=['A','B','C','D'];pe=['E','F','G','H']
  positions=[i for i in range(234,285) if all(i in human[c] and 'CA' in human[c][i] for c in hm)]
  target=np.concatenate([xyz(human[c],positions) for c in hm]);best=None
  for perm in itertools.permutations(pm):
   moving=np.concatenate([xyz(model[c],positions) for c in perm]);rms,r,t=fit(moving,target)
   if best is None or rms<best[0]: best=(rms,r,t,perm)
  rms,r,t,perm=best
  epos=[i for i in range(48,97) if all(i in human[c] and 'CA' in human[c][i] for c in he)]
  etarget=np.concatenate([xyz(human[c],epos) for c in he]); ebest=None
  for eperm in itertools.permutations(pe):
   moving=np.concatenate([xyz(model[c],epos) for c in eperm])@r+t
   erms=float(np.sqrt(np.mean(np.sum((moving-etarget)**2,axis=1))))
   if ebest is None or erms<ebest[0]:ebest=(erms,eperm)
  row={'seed':int(folder.name.split('seed')[1]),'sample':int(f.stem.split('_')[-1]),'MCU_TM_CA_RMSD_A':rms,'EMRE_CA_RMSD_after_MCU_fit_A':ebest[0],'MCU_CA_count':len(target),'EMRE_CA_count':len(etarget),'predicted_MCU_order_for_human_ACEG':','.join(perm),'predicted_EMRE_order_for_human_BDFH':','.join(ebest[1])};rows.append(row)
  if row['seed']==31 and row['sample']==0:
   fig=plt.figure(figsize=(10,5));ax=fig.add_subplot(121,projection='3d');ax2=fig.add_subplot(122,projection='3d')
   for a,el,az in [(ax,20,20),(ax2,85,20)]:
    for c in hm:
     pts=xyz(human[c],positions);a.plot(*pts.T,color='#BBBBBB',lw=2,alpha=.8)
    for c in pm:
     pts=xyz(model[c],positions)@r+t;a.plot(*pts.T,color='#3973AC',lw=1.3)
    for c in he:
     pts=xyz(human[c],epos);a.plot(*pts.T,color='#333333',lw=2)
    for c in pe:
     pts=xyz(model[c],epos)@r+t;a.plot(*pts.T,color='#E68935',lw=2)
     markers=xyz(model[c],[i for i in contact_positions if i in epos])@r+t;a.scatter(*markers.T,color='#B72E32',s=5,depthshade=False)
    a.set_box_aspect((1,1,1));a.view_init(el,az);a.set_axis_off()
   fig.suptitle('Human 6O5B / bovine reference seed 31, model 0\nMCU: gray / blue; EMRE: black / orange; mapped interface: red dots')
   fig.text(.5,.03,f'MCU fit: {rms:.2f} A; EMRE after MCU fit: {ebest[0]:.2f} A. Predicted structure, not experimental validation.',ha='center',fontsize=9)
   fig.savefig(ROOT/'reference_human_CA_superposition.png',dpi=200,facecolor='white');plt.close(fig)
with (ROOT/'reference_human_geometry.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print(json.dumps(rows,indent=2))
