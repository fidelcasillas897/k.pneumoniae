"""Validate the archived summary tables, using Python 3.10+ standard library."""
from pathlib import Path
import csv
from statistics import median
from collections import Counter
root=Path(__file__).resolve().parents[1]/'data'
def get(key):
    with next(root.glob(key+'_*.csv')).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))
def check(ok,what):
    if not ok:
        raise ValueError(what)
def primary(k):
    return [r for r in get(k) if r['primary_47']=='yes']
a=get('S1')
check(len(a)==50 and len({r['assembly_accession'] for r in a})==50,'assembly IDs')
for label,copies,clusters,vid,n,c,k,v in [('primary',primary('S2a'),primary('S2b'),'variant_47',47,325,152,60),('expanded',get('S2a'),get('S2b'),'variant_50',50,342,158,64)]:
    check((len({r['assembly_accession'] for r in copies}),len(copies),len(clusters),len({r[vid] for r in copies}))==(n,c,k,v),label)
    counts=Counter(r['cluster_id'] for r in copies)
    check(counts=={r['cluster_id']:int(r['cluster_copy_count']) for r in clusters},'cluster sizes')
    settings=[r for r in get('S6') if int(r['panel_size'])==n]
    check(len({(r['max_gap_bp'],r['window_bp']) for r in settings})==225,'grid')
    ref=[r for r in settings if r['max_gap_bp']=='1000' and r['window_bp']=='2000']
    check(len(ref)==1 and int(ref[0]['clusters'])==k and int(ref[0]['copies_changed_context'])==0,'reference')
    print(label,n,'assemblies,',c,'copies,',k,'clusters,',v,'variants')
copies=primary('S2a')
check(len({(r['variant_47'],r['context']) for r in copies})==60,'context exclusivity')
for r in get('S7b'):
    cc=Counter(x['context'] for x in copies if x['assembly_accession']==r['assembly_accession'])
    check([cc[k] for k in ('Tyr','Ser','Pro','Lys+Val')]==[int(r[k+'_copies']) for k in ('tyr','ser','pro','lys_val')],'S7b')
check(len(get('S7a'))==23 and len(get('S7b'))==47,'ST counts')
pairs=get('S4')
check(len({tuple(sorted([r['variant_a'],r['variant_b']])) for r in pairs})==1770,'unique pairs')
for tag,n,ident,mfe in [('within',591,94.96,2.14),('between',1179,54.11,4.54)]:
    group=[r for r in pairs if r['context_comparison']==tag]
    check(len(group)==n and round(median(float(r['pairwise_identity_pct']) for r in group),2)==ident and round(median(float(r['distance_MFE']) for r in group),2)==mfe,tag)
    print(tag,n,'pairs, median identity',ident,'%, median MFE distance',mfe)
check(sum(int(r['length_nt']) for r in get('S3a'))==len(get('S3b'))==8046,'profiles')
check(all((int(r['exceedances'])+1)/10000==float(r['p']) for r in get('S10b')),'permutation P values')
print('Checks passed.')
