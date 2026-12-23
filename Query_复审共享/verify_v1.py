"""v1 离线校验，Python 3.10+。只读。可在发布目录中运行 python verify_v1.py 。"""
from pathlib import Path
from collections import defaultdict,Counter
from contextlib import ExitStack
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from zipfile import ZipFile
import csv,json,hashlib,gzip,math,os,sys
ROOT=Path(__file__).resolve().parent
def rows(p):
    with (ROOT/p).open(encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        while chunk:=f.read(2**21):h.update(chunk)
    return h.hexdigest()
def codes(p):
    rr=list(rows(p));v={r['Query_ID']:r for r in rr};assert len(v)==len(rr),p
    return v
def site(r):
    return tuple(r[t] for t in ('Query_ID','Auth_Chain','Auth_Seq_ID','Insertion_Code'))
def endpoint(r,n):
    return (r['Query_ID'],r['Chain_'+n],r['Author_Residue_'+n],r['Insertion_'+n])
def pair(r):return frozenset((endpoint(r,'1'),endpoint(r,'2')))
def val(p):return json.loads((ROOT/p).read_bytes())
def only(r):return {k for k,s in r.items() if s=='1'}
ZS={}
def probe(job):
    i,file,sm,cat,n,atm,expected,locations=job
    name,entry=file.rsplit('/',1)
    if name not in ZS:ZS[name]=ZipFile(ROOT/name)
    raw=ZS[name].read(entry);assert hashlib.sha256(raw).hexdigest()==sm,i
    keys=defaultdict(set);coord={};na=bad=zero=0;ca_only=True
    for line in raw.splitlines():
        if line[:6] not in (b'ATOM  ',b'HETATM'):continue
        a=line[12:16].strip();loc=line[17:27];oc=float(line[54:60]);na+=1;group=keys[loc]
        if 0<oc<=1:
            group.add(a)
            if a!=b'CA':ca_only=False
        elif oc==0:zero+=1
        else:bad+=1
        if loc in locations:
            atom=(locations[loc],a.decode())
            assert atom not in coord,(i,'duplicate',a)
            coord[atom]=(float(line[30:38]),float(line[38:46]),float(line[46:54]),oc,float(line[60:66]))
    assert na==atm and len(keys)==n,(i,na,atm,len(keys),n)
    v=sum(b'CA' in a for a in keys.values());t=sum({b'N',b'CA',b'C'}<=a for a in keys.values());m=sum({b'N',b'CA',b'C',b'O'}<=a for a in keys.values())
    assert (v,t,m,zero,bad)==expected,(i,v,t,m,zero,bad,expected)
    category='ZERO' if zero==na else 'CA_ONLY' if ca_only and v else 'PARTIAL' if m==0 else 'SHORT' if n<50 else 'LIMITED' if m<50 else 'STANDARD'
    assert category==cat,i
    return i,na,coord
def main():
    assert __debug__,'Run without -O'
    stat=val('release_summary.json');counts=Counter()
    old=codes('来源归档/初筛文件索引.tsv');qs=codes('Query总表.tsv')
    ss=codes('初筛文件索引.tsv');sp=codes('专用与复核/专用坐标索引.tsv')
    assert set(ss).isdisjoint(sp) and set(ss)|set(sp)==set(old)
    d=codes('默认完整覆盖对象.tsv');st=codes('严格几何子集/对象.tsv');out=codes('专用与复核/默认集以外全部对象及原因.tsv')
    assert not set(d)&set(out) and set(d)|set(out)==set(qs) and set(st)<=set(d)<=set(ss)
    assert len(qs)==stat['objects']==27595
    assert sum(bool(q['File']) for q in qs.values())==stat['exported']==27567
    orig=codes('来源归档/默认完整覆盖对象.tsv')
    flagged={r['Query_ID'] for r in rows('复核依据/默认集需复核位点.tsv')}
    assert set(d)==(set(orig)&set(ss))-flagged
    bond=Counter(r['Query_ID'] for r in rows('复核依据/侧链键长与公开坐标对照.tsv'))
    assert len(bond)==238 and sum(bond.values())==790
    for i,q in qs.items():
        assert (i in ss)==bool(q['Target_Screen_File'])==(q['Standard_Screen']=='1')
        assert (i in d)==(q['Default_Complete_Site_Set']=='1')==(not q['Default_Exclusion_Reason'])
        assert (i in st)==(q['Strict_Geometry_Set']=='1')==(not q['Strict_Exclusion_Reason'])
        assert bond[i]==int(q['Side_Bond_Flags'] or 0)
        if bond[i]:assert 'SIDE_BOND_DEVIATION' in q['Quality_Flags'] and q['Geometry_Quality_Status']=='SOURCE_GEOMETRY_FLAG'
        if i in st:assert not q['Quality_Flags'] and q['Geometry_Quality_Status']=='NO_GEOMETRY_FLAG' and q['Valid_N_CA_C_O']==q['Screen_Residues'] and q['Screen_Zero_Occupancy']==q['Screen_Invalid_Occupancy']=='0'
        if i in ss or i in sp:
            if int(q['Valid_N_CA_C_O'])<int(q['Screen_Residues']):assert 'SCREEN_BACKBONE_PARTIAL' in q['Quality_Flags']
    assert Counter(q['Screen_Group'] for q in qs.values())==stat['screen_categories']
    take={};loc=defaultdict(dict);idset=defaultdict(list);doi=0
    for r in rows('位点证据.tsv'):
        counts['site_rows']+=1;i=r['Query_ID']
        assert (r['Default_Site']=='1')==(i in d and r['Qualified_Site']=='1')
        if r['Citation_DOI_Supplement']:
            assert '24512853' in r['Feature_PMIDs'].split(';') and '24512853' not in r['Experimental_Annotation_PMIDs'].split(';')
            doi+=1
        if r['Default_Site']!='1':continue
        assert not r['Local_Geometry_Flags'] and not r['Site_Review_Codes'] and r['Screen_Coordinates']=='1'
        assert r['Position_Evidence']=='SIFTS_EXACT_RESIDUE' and r['Local_Identity']=='CANONICAL_MATCH'
        assert r['Backbone_Status']=='COMPLETE' and r['Sidechain_Status'] in ('COMPLETE','NO_SIDECHAIN_GLY')
        k=site(r);assert k not in take;take[k]=r;idset[i].append(k)
        fixed=f"{r['Observed_Residue']:>3} {k[1]:1}{int(k[2]):4}{k[3]:1}".encode('ascii')
        loc[i][fixed]=k
    assert doi==6 and counts['site_rows']==stat['site_evidence_rows']
    for i,q in d.items():
        assert len(idset[i])==int(q['Qualified_Physical_Sites'])
        assert len({take[t]['UniProt_Pos'] for t in idset[i]})==int(q['Known_Exact_Target_Positions'])
    for f,ids in [('默认完整覆盖合格位点.tsv',d),('严格几何子集/位点.tsv',st)]:
        remain={k for k in take if k[0] in ids}
        for r in rows(f):
            k=site(r);remain.remove(k)
            assert all(v==take[k][c] for c,v in r.items())
        assert not remain
    observed=defaultdict(dict)
    with gzip.open(ROOT/'位点实测原子.tsv.gz','rt',encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            counts['all_atom_rows']+=1;k=site(r)
            if k in take:
                a=r['Atom'];assert a not in observed[k];observed[k][a]=tuple(float(r[c]) for c in ['X','Y','Z','Occupancy','B_Factor'])
    assert len(observed)==len(take)==stat['default_sites']
    jobs=[];files=defaultdict(set)
    for i,q in old.items():
        v=qs[i];p=v['Target_Screen_File'] or v['Special_Screen_File'];name,member=p.rsplit('/',1)
        assert member==q['Target_Screen_File'].split('/')[1] and member not in files[name]
        files[name].add(member)
        if i in ss:assert p==q['Target_Screen_File']==ss[i]['Target_Screen_File'] and ss[i]['Target_Screen_SHA256']==q['Target_Screen_SHA256']
        else:assert p==sp[i]['Special_Screen_File'] and sp[i]['Screen_File_SHA256']==q['Target_Screen_SHA256']
        assert v['Screen_File_SHA256']==q['Target_Screen_SHA256']
        expected=tuple(int(v[a]) for a in ('Valid_CA_Residues','Valid_N_CA_C','Valid_N_CA_C_O','Screen_Zero_Occupancy','Screen_Invalid_Occupancy'))
        jobs.append((i,p,q['Target_Screen_SHA256'],v['Screen_Group'],int(q['Target_Screen_Residues']),int(q['Target_Screen_Atoms']),expected,loc.get(i,{})))
    for name,members in files.items():
        with ZipFile(ROOT/name) as z:assert len(z.namelist())==len(members) and set(z.namelist())==members
    print('Checking all screening files',len(jobs),flush=True)
    with ProcessPoolExecutor(min(5,os.cpu_count() or 1)) as pool:
        for i,na,coord in pool.map(probe,jobs,chunksize=32):
            counts['checked_screen_files']+=1;counts['checked_screen_atoms']+=na
            if i in ss:counts['standard_atoms']+=na
            if i not in d:continue
            for k in idset[i]:
                a=observed[k];allnames={'N','CA','C','O'}|set(filter(None,take[k]['Required_Side_Atoms'].split(';')))
                assert allnames<=a.keys() and all(0<a[n][3]<=1 for n in allnames)
                for nm,xyz in a.items():
                    assert coord[k,nm]==xyz,(i,k,nm)
                    counts['compared_default_site_atoms']+=1
    assert counts['standard_atoms']==stat['screen_atoms'] and counts['checked_screen_files']==27296
    print('Recomputing geometry',flush=True)
    expected={frozenset((x,y)) for lst in idset.values() for x,y in combinations(lst,2)}
    done={};short={}
    for r in rows('位点间实测距离.tsv'):
        k=pair(r);expected.remove(k);x=endpoint(r,'1');y=endpoint(r,'2');a,b=observed[x],observed[y];done[k]=r
        assert r['Distance_Review']=='NO_FLAG_AT_ENDPOINTS' and r['Default_Pair']=='1'
        assert take[x]['UniProt_Pos']==r['UniProt_Pos_1'] and take[y]['UniProt_Pos']==r['UniProt_Pos_2']
        assert abs(math.dist(a['CA'][:3],b['CA'][:3])-float(r['CA_Distance_A']))<=0.0005001
        if r['Minimum_Sidechain_Distance_A']:
            closest=min(math.dist(a[j][:3],b[l][:3]) for j in take[x]['Required_Side_Atoms'].split(';') for l in take[y]['Required_Side_Atoms'].split(';'))
            assert abs(closest-float(r['Minimum_Sidechain_Distance_A']))<=0.0005001
            assert abs(closest-math.dist(a[r['Sidechain_Atom_1']][:3],b[r['Sidechain_Atom_2']][:3]))<=.000001
            short[k]=r
        else:assert r['Sidechain_Distance_Status']=='NO_SIDECHAIN_GLY' and 'GLY' in (take[x]['Observed_Residue'],take[y]['Observed_Residue'])
    assert not expected and len(done)==stat['default_pairs'] and len(short)==stat['default_side_distances']
    for p,bucket,ids in [('最短侧链距离.tsv',short,d),('严格几何子集/位点间距离.tsv',done,st),('严格几何子集/最短侧链距离.tsv',short,st)]:
        remain={k for k,r in bucket.items() if r['Query_ID'] in ids}
        for r in rows(p):
            k=pair(r);remain.remove(k);assert r==bucket[k]
        assert not remain
    avoid={pair(r) for r in rows('复核依据/默认集涉及复核的距离.tsv')}
    assert len(avoid)==95 and avoid.isdisjoint(done)
    changed={pair(r) for r in rows('专用与复核/原默认集需复核的距离.tsv') if r['Distance_Review']=='ENDPOINT_REVIEW'}
    assert changed==avoid
    total=0
    for r in rows('专用与复核/全量距离与端点判定.tsv'):
        total+=1
        if pair(r) in avoid:assert r['Distance_Review']=='ENDPOINT_REVIEW' and r['Default_Pair']=='0'
    assert total==51295
    refs=list(rows('文献目录.tsv'));assert len(refs)==2016 and all(a['Title'] for a in refs)
    assert sum(1 for a in refs if a['Snapshot_File'] and (ROOT/a['Snapshot_File']).is_file())==25
    assert next(a for a in refs if a['PMID']=='24512853')['DOI']=='10.1016/j.febslet.2013.10.021'
    if (ROOT/'文件校验清单.tsv').exists():
        for r in rows('文件校验清单.tsv'):
            p=ROOT/r['File'];assert p.stat().st_size==int(r['Bytes']) and digest(p)==r['SHA256'],p
            counts['manifest_checked']+=1
    print(json.dumps(dict(counts,default=len(d),default_sites=len(take),default_pairs=len(done),side_distances=len(short),strict=len(st),former_pairs_removed=len(avoid),ok=True)))
if __name__=='__main__':main()
