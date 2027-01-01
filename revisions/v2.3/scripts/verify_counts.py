"""CDL-006 revision. Recount published endpoints and preserve shared cluster membership.
Arguments: v2.2 source directory and output JSON. Set AFK_DATA_ROOT as for v2.2.
The output contains only summaries. No raw scores or identifiers are exported.
"""
from pathlib import Path
import sys, csv, json, hashlib, os, importlib, collections
import numpy as np
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'scripts'))
a=importlib.import_module('run_exp039_domain_stratification_and_tie_invariance')
g=importlib.import_module('run_exp041_site_class_specificity')
m=json.loads((root/'data_manifest.json').read_text())
for f in m['files']:
    with (Path(os.environ['AFK_DATA_ROOT'])/f['relative_path']).open('rb') as stream:
        if hashlib.file_digest(stream,'sha256').hexdigest()!=f['sha256']:
            raise ValueError(f['id'])
K=set(a.load_meta())
domains,_=a.load_catalytic_domains(K)
ref,*_=a.load_bidirectional_clean_omnipath(K)
_,auto=a.parse_uniprot_autophospho(K)
regions,_=g.build_region_map(K)
family=g.PDHK_FAMILY
total=0
pairs=[]; labels=[]; seen=set()
classes={c:collections.defaultdict(lambda:[0,0]) for c in g.CLASSES}
co=[collections.defaultdict(lambda:[0,0]) for i in range(2)]
any_count=0
with a.HUMAN_CSV.open() as f:
    for row in csv.DictReader(f):
        total+=1
        p=row['substrate_accession']; pos=int(row['unp_residue_number'])
        key=p,row['unp_residue_name']+str(pos)
        assert key not in seen
        seen.add(key)
        vals=json.loads(row['kinase_scores'])
        assert vals.keys()==K
        # A single pass over a score vector, independent of the original worker splits.
        cut=sorted(vals.values(),reverse=True)[9]
        region,_=g.classify(regions,p,pos)
        c=classes[region][p]
        hits=sum(vals[k]>=cut for k in family)
        c[0]+=hits;c[1]+=len(family)
        if region=='act_segment': any_count+=int(hits>0)
        if vals[family[-1]]>=cut:
            d=co[int(region!='act_segment')][p]
            d[0]+=int(hits>=2); d[1]+=1
        if p not in K:continue
        ext=set(ref.get(key,{}))-{p}
        isauto=key in auto
        if not (ext or isauto): continue
        inside=a.is_in_catalytic_domain(p,pos,domains)
        high=row['confidence_classification'] in ('high','very high')
        ranking=sorted(vals,key=vals.get,reverse=True)
        me=ranking[0]==p
        margin=vals[p]-vals[ranking[int(me)]]
        if isauto != bool(ext): labels.append((p,isauto,high,inside,me,margin))
        if not ext:continue
        tied=vals[ranking[0]]==vals[ranking[1]]
        raw=ranking[0] in ext
        dual=ranking[int(me)] in ext
        two=bool(set(ranking[:2])&ext)
        pairs.append((p,high,inside,me,raw,dual,two,tied))
B=20000;SEED=42
def ci(v,prec=2):
    if not np.all(np.isfinite(v)):raise ArithmeticError('undefined bootstrap replicate')
    return np.percentile(v,[2.5,97.5],method='linear').round(prec).tolist()
def joint(groups):
    # One shared multiplicity for each protein per replicate, including missing cells as 0/0 contributions.
    keys=sorted(set().union(*[set(c) for c in groups]))
    mat=np.array([[x for d in groups for x in d.get(k,(0,0))] for k in keys],dtype=np.int64)
    rng=np.random.default_rng(SEED)
    z=np.vstack([mat[rng.integers(0,len(keys),(100,len(keys)))].sum(axis=1) for i in range(B//100)])
    return z[:,::2]/z[:,1::2]*100
def contrast(A,C):
    u,v=joint([A,C]).T
    info={'shared':len(set(A)&set(C)),'proteins':[len(A),len(C)],'union':len(set(A)|set(C)),
          'counts':[np.sum(list(x.values()),axis=0).tolist() for x in (A,C)],
          'difference_ci_pp':ci(u-v),'group_ci_pct':[ci(u),ci(v)]}
    if np.all(v>0):info['ratio_ci']=ci(u/v)
    return info
def rows(h,i):
    return [r for r in pairs if (h is None or r[1]==h) and (i is None or r[2]==i)]
def tbl(x):
    n=len(x)
    c=[sum(y) for y in zip(*(r[3:] for r in x))]
    return dict(n=n,proteins=len({r[0] for r in x}),self_first=c[0],raw=c[1],external=c[2],top2=c[3],ties=c[4])
def counts(x,col):
    d=collections.defaultdict(lambda:[0,0])
    for r in x:d[r[0]][0]+=int(r[col]);d[r[0]][1]+=1
    return d
def auc(inside=None,selfonly=False):
    sub=[r for r in labels if r[2] and (inside is None or r[3]==inside) and (not selfonly or r[4])]
    keys=sorted({r[0] for r in sub})
    idx={p:j for j,p in enumerate(keys)}
    Z=[[(idx[r[0]],r[-1]) for r in sub if r[1]==flag] for flag in (True,False)]
    ai,x=map(np.array,zip(*Z[0]));bi,y=map(np.array,zip(*Z[1]))
    A=np.eye(len(keys))[ai];C=np.eye(len(keys))[bi]
    delta=x[:,None]-y
    mat=A.T@((delta>0)+0.5*(delta==0))@C
    rng=np.random.default_rng(SEED)
    mult=rng.multinomial(len(keys),np.ones(len(keys))/len(keys),size=B)
    den=(mult@A.sum(0))*(mult@C.sum(0))
    mask=den>0
    score=np.sum((mult@mat)*mult,axis=1)[mask]/den[mask]
    return dict(n=[len(x),len(y)],shared=len(set(ai)&set(bi)),auroc=round(mat.sum()/delta.size,4),
                valid=int(mask.sum()),ci=ci(score,4))
assert total==211888 and len(pairs)==620
assert all(not r[7] and r[4]<=r[5]<=r[6] for r in pairs)
res={'seed':SEED,'replicates':B,'human_rows':total,'family_any_hits':any_count,'B':{},'area':{},
     'co':contrast(*co),'family':{},'auc':{}}
for name,h in [('all',None),('high',True),('other',False)]:
    rr=rows(h,None)
    res['B'][name]={k:tbl(rows(h,i)) for k,i in [('all',None),('in',True),('out',False)]}
    res['B'][name]['external_minus_raw_ci_pp']=contrast(counts(rr,5),counts(rr,4))['difference_ci_pp']
    res['area'][name]=contrast(counts(rows(h,False),3),counts(rows(h,True),3))
v=joint([counts(rows(h,i),3) for h in (True,False) for i in (False,True)])
res['interaction_ci_pp']=ci(v[:,0]-v[:,1]-v[:,2]+v[:,3])
for k in ('unannotated_region','pk_domain_other','pk_domain_act_unresolved','other_domain'):
    res['family'][k]=contrast(classes['act_segment'],classes[k])
for k,i in [('all',None),('in',True),('out',False)]:
    for b in (True,False):res['auc'][k+('_self' if b else '')]=auc(i,b)
assert res['B']['high']['all']['external']==150 and res['co']['counts']==[[73,76],[99,416]]
Path(sys.argv[2]).write_text(json.dumps(res,indent=2)+'\n')
