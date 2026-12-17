"""Map conserved human MCU-EMRE experimental contacts from PDB 6O5B onto bovine sequences."""
from pathlib import Path
import sys, json, csv
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'python_deps'))
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

d = MMCIF2Dict(str(ROOT / 'public_sources/6O5B.cif'))
human = [s.replace('\n', '').replace(' ', '') for s in d['_entity_poly.pdbx_seq_one_letter_code_can']]
records = {r.id: str(r.seq) for r in SeqIO.parse(ROOT / 'prediction_inputs.fasta', 'fasta')}
mcu = json.loads((ROOT / 'public_sources/bovine_MCU.json').read_text())
assert mcu['organism']['taxonId'] == 9913
cached = str(next(SeqIO.parse(ROOT / 'bovine_MCU_A0AAA9SGL4.fasta', 'fasta')).seq)
assert cached == mcu['sequence']['value'], 'MCU sequence changed since cached input'
aligner = Align.PairwiseAligner(mode='global', substitution_matrix=substitution_matrices.load('BLOSUM62'), open_gap_score=-10, extend_gap_score=-0.5)
maps = []
with (ROOT / 'human_bovine_alignments.txt').open('w') as f:
    for name, h, b in [('MCU', human[0], cached), ('EMRE', human[1], records['reference'])]:
        alignment = aligner.align(h, b)[0]
        f.write(name + '\n' + str(alignment) + '\n')
        mapping = {}
        for hi, bi in zip(*alignment.indices):
            if hi >= 0 and bi >= 0:
                mapping[int(hi)+1] = int(bi)+1
        maps.append(mapping)

s = MMCIFParser(QUIET=True).get_structure('6O5B', ROOT / 'public_sources/6O5B.cif')[0]
emre_chains = d['_entity_poly.pdbx_strand_id'][1].split(',')
mcu_chains = d['_entity_poly.pdbx_strand_id'][0].split(',')
atoms = [a for c in s if c.id in mcu_chains for a in c.get_atoms() if a.element != 'H' and a.parent.id[0] == ' ']
search = NeighborSearch(atoms)
pairs = {}
for chain_id in emre_chains:
    for residue in s[chain_id]:
        if residue.id[0] != ' ':
            continue
        for atom in residue:
            if atom.element == 'H':
                continue
            for other in search.search(atom.coord, 5.0, 'A'):
                key = (chain_id, residue.id[1], other.parent.parent.id, other.parent.id[1])
                dist = float(np.linalg.norm(atom.coord-other.coord))
                pairs[key] = min(pairs.get(key, float('inf')), dist)
rows = []
for (ec, ep, mc, mp), distance in sorted(pairs.items()):
    eb, mb = maps[1].get(ep), maps[0].get(mp)
    assert eb is not None and mb is not None, 'Unmapped contact residue'
    rows.append(dict(emre_chain=ec, human_emre_pos=ep, human_emre_aa=human[1][ep-1], bovine_emre_pos=eb,
                     bovine_emre_aa=records['reference'][eb-1], mcu_chain=mc, human_mcu_pos=mp,
                     bovine_mcu_pos=mb, min_heavy_atom_distance_A=round(distance, 3), within_4A=distance <= 4,
                     reference_corresponding_residue_retained_in_skip=eb <= 38))
with (ROOT / 'human_experimental_contacts_mapped_to_bovine.tsv').open('w', newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
summary = {'template':'6O5B', 'method':'minimum interchain heavy-atom distance <=5A; sensitivity <=4A',
 'alignment':'global BLOSUM62; gap open -10, extension -0.5', 'experimental_emre_chains':emre_chains,
 'mcu_chains_including_extra_NTD_fragments':mcu_chains,'bovine_MCU_current_sequence_matches_cached':True,
 'unique_bovine_emre_contact_positions_5A':sorted({r['bovine_emre_pos'] for r in rows}),
 'unique_bovine_emre_contact_positions_4A':sorted({r['bovine_emre_pos'] for r in rows if r['within_4A']}),
 'any_reference_interface_position_retained_in_skip':any(r['reference_corresponding_residue_retained_in_skip'] for r in rows),
 'caveat':'Experimental human contacts mapped by sequence homology, not a bovine predicted complex or functional assay.'}
(ROOT/'interface_mapping_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
