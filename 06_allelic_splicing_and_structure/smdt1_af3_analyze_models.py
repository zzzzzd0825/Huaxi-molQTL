"""Compute AlphaFold 3 MCU-EMRE hexamer interface geometry and contact metrics."""
from pathlib import Path
import sys, json, csv, zipfile, shutil
from collections import Counter
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'python_deps'))
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.SeqUtils import seq1

expected=json.loads((ROOT/'alphafold_jobs_seeds31_77_109.json').read_text())
expected={j['name']:j for j in expected}
template=list(csv.DictReader((ROOT/'human_experimental_contacts_mapped_to_bovine.tsv').open(),delimiter='\t'))
exp_pairs={(int(r['bovine_emre_pos']),int(r['bovine_mcu_pos'])) for r in template}
exp_positions={p[0] for p in exp_pairs}
modelrows=[]; pairrows=[]; chainrows=[]; contactrows=[]; audit=[]
dest=ROOT/'alphafold_models'; dest.mkdir(exist_ok=True)
for archive in sorted(ROOT.glob('fold_bovine*seed*.zip')):
 with zipfile.ZipFile(archive) as z:
  reqs=[n for n in z.namelist() if n.endswith('_job_request.json')]
  assert len(reqs)==1,(archive,reqs)
  req=json.loads(z.read(reqs[0])); assert len(req)==1
  req=req[0]; name=req['name']; e=expected[name]
  assert list(map(int,req['modelSeeds']))==list(map(int,e['modelSeeds']))
  actual=[(v['proteinChain']['sequence'],v['proteinChain']['count']) for v in req['sequences']]
  wanted=[(v['proteinChain']['sequence'],v['proteinChain']['count']) for v in e['sequences']]
  assert actual==wanted,(name,'input mismatch')
  group=name.split('MCU4_')[1].split('4_full')[0]; seed=int(req['modelSeeds'][0])
  folder=dest/f'{group}_seed{seed}'; folder.mkdir(exist_ok=True)
  for n in z.namelist():
   target=(folder/n).resolve(); assert target.is_relative_to(folder.resolve()),n
  z.extractall(folder)
  prefix=reqs[0].removesuffix('_job_request.json')
  required=[f'{prefix}_{kind}_{i}.{ext}' for i in range(5) for kind,ext in [('model','cif'),('summary_confidences','json'),('full_data','json')]]
  assert all(n in z.namelist() for n in required),name
  audit.append(dict(job=name,group=group,seed=seed,samples=5,input_verified=True,archive=archive.name))
 for sample in range(5):
  base=dict(group=group,seed=seed,sample=sample)
  summary=json.loads((folder/f'{prefix}_summary_confidences_{sample}.json').read_text())
  full=json.loads((folder/f'{prefix}_full_data_{sample}.json').read_text())
  structure=MMCIFParser(QUIET=True).get_structure(name,folder/f'{prefix}_model_{sample}.cif')[0]
  sequence={c.id:''.join(seq1(r.resname) for r in c if r.id[0]==' ') for c in structure}
  assert Counter(sequence.values())==Counter({actual[0][0]:4,actual[1][0]:4})
  mcu=[c for c,s in sequence.items() if s==actual[0][0]]
  pep=[c for c,s in sequence.items() if s==actual[1][0]]
  ids=summary['chain_ids']; assert set(ids)==set(sequence)
  chainidx={c:i for i,c in enumerate(ids)}
  tokens=list(zip(full['token_chain_ids'],full['token_res_ids']))
  assert len(tokens)==len(set(tokens))==4*(len(actual[0][0])+len(actual[1][0]))
  tidx={p:i for i,p in enumerate(tokens)}
  for c,s in sequence.items(): assert {(c,i) for i in range(1,len(s)+1)} <= set(tokens)
  pae=np.asarray(full['pae'],dtype=np.float32); assert pae.shape==(len(tokens),len(tokens))
  del full
  atoms=[a for c in mcu for a in structure[c].get_atoms() if a.element not in ('H','D')]
  search=NeighborSearch(atoms); contacts={}
  for c in pep:
   for a in structure[c].get_atoms():
    if a.element in ('H','D'): continue
    for b in search.search(a.coord,5.0,'A'):
     key=(c,a.parent.id[1],b.parent.parent.id,b.parent.id[1])
     d=float(np.linalg.norm(a.coord-b.coord)); contacts[key]=min(contacts.get(key,float('inf')),d)
  for (pc,pp,mc,mp),d in contacts.items():
   pi,mi=tidx[(pc,pp)],tidx[(mc,mp)]
   contactrows.append(dict(**base,peptide_chain=pc,peptide_position=pp,mcu_chain=mc,mcu_position=mp,distance_A=d,pae_peptide_row_mcu_col=float(pae[pi,mi]),pae_mcu_row_peptide_col=float(pae[mi,pi]),matches_human_contact_pair=(pp,mp) in exp_pairs if group=='reference' else 'not_homologous'))
  for c in ids:
   ca=[r['CA'].bfactor for r in structure[c] if 'CA' in r]
   atomconf=[a.bfactor for a in structure[c].get_atoms()]
   chainrows.append(dict(**base,chain=c,entity='MCU' if c in mcu else group,length=len(sequence[c]),mean_CA_plddt=float(np.mean(ca)),mean_atom_plddt=float(np.mean(atomconf))))
  for pc in pep:
   for mc in mcu:
    pairs=[(pp,mp,d) for (ec,pp,m,mp),d in contacts.items() if ec==pc and m==mc]
    localpae=[float((pae[tidx[(pc,pp)],tidx[(mc,mp)]]+pae[tidx[(mc,mp)],tidx[(pc,pp)]])/2) for pp,mp,d in pairs]
    pairrows.append(dict(**base,peptide_chain=pc,mcu_chain=mc,chain_pair_iptm=summary['chain_pair_iptm'][chainidx[pc]][chainidx[mc]],residue_pairs_5A=len(pairs),residue_pairs_4A=sum(d<=4 for pp,mp,d in pairs),peptide_contact_residues=len({pp for pp,mp,d in pairs}),mean_contact_bidirectional_PAE_A=float(np.mean(localpae)) if localpae else None))
  cp=[summary['chain_pair_iptm'][chainidx[p]][chainidx[m]] for p in pep for m in mcu]
  recovered={(pp,mp) for (pc,pp,mc,mp) in contacts}&exp_pairs if group=='reference' else set()
  modelrows.append(dict(**base,iptm=summary['iptm'],ptm=summary['ptm'],ranking_score=summary['ranking_score'],has_clash=summary['has_clash'],mcu_peptide_pair_iptm_min=min(cp),mcu_peptide_pair_iptm_max=max(cp),mcu_peptide_pair_iptm_mean=float(np.mean(cp)),total_contact_residue_pairs_5A=len(contacts),human_contact_pair_recall=len(recovered)/len(exp_pairs) if group=='reference' else None,human_contact_positions_recovered=len({p for p,m in recovered}) if group=='reference' else None))
  print(group,seed,sample,'ipTM',summary['iptm'],'pair range',min(cp),max(cp),flush=True)
for filename,rows in [('model_metrics.tsv',modelrows),('chain_metrics.tsv',chainrows),('chain_pair_metrics.tsv',pairrows),('model_contacts.tsv',contactrows)]:
 if rows:
  with (ROOT/filename).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader();w.writerows(rows)
(ROOT/'downloaded_model_audit.json').write_text(json.dumps({'verified':audit,'missing_jobs':sorted(set(expected)-{a['job'] for a in audit}),'note':'Five model samples per seed are model samples, not biological replicates. PAE summaries use only geometrical contact pairs; missing means no contacts. Template contact recall collapses equivalent subunit identities and is not a structural alignment score.'},indent=2))
