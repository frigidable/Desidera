"""SBF-08: acquire official MIST v1.2 nonrotating grids; package raw members.
No population fit or distance inference in this acquisition step.
"""
import argparse, hashlib, json, re, tarfile, tempfile, zipfile
from pathlib import Path

BASE = 'https://mist.science/data/tarballs_v1.2/'
SYSTEMS = ('DECam', 'HSC', 'UBVRIplus')
METALS = {-2.5, -2.0, -1.75, -1.5, -1.25, -1.0, -0.75}
PAT = re.compile(r'_feh_([mp])([0-9]+(?:\.[0-9]+)?)_afe_p0\.0_vvcrit0\.0_', re.I)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def select(name, system):
    p=Path(name).name
    m=PAT.search(p)
    if not m or not p.lower().endswith('_'+system.lower()+'.iso.cmd'): return None
    z=float(m[2])*(-1 if m[1].lower()=='m' else 1)
    return z if z in METALS else None

def acquire(root, system):
    import truststore
    truststore.inject_into_ssl()
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    name=f'MIST_v1.2_vvcrit0.0_{system}.txz'
    p=root/name
    if not p.exists():
        tmp=p.with_suffix('.txz.part')
        sess=requests.Session()
        sess.mount('https://',HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
        print('DOWNLOAD',name,flush=True)
        with sess.get(BASE+name,stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with tmp.open('wb') as f:
                for chunk in r.iter_content(1024*1024): f.write(chunk)
        with tmp.open('rb') as f:
            if f.read(6)!=b'\xfd7zXZ\x00': raise ValueError(f'Not an XZ archive: {tmp}')
        tmp.replace(p)
    else: print('CACHE',name,flush=True)
    return p

def pack_one(p,system,out):
    seen={}
    with tarfile.open(p,'r|xz') as t:
        for m in t:
            z=select(m.name,system)
            if z is None or not m.isfile(): continue
            if z in seen: raise ValueError(f'Duplicate {system} {z}')
            raw=t.extractfile(m).read()
            if not raw or b'initial_mass' not in raw[:65536] or b'phase' not in raw[:65536]:
                raise ValueError(f'Missing required MIST column headers: {m.name}')
            dest='MIST/'+system+'/'+Path(m.name).name
            out.writestr(dest,raw)
            seen[z]={'member':m.name,'returned_path':dest,'sha256':hashlib.sha256(raw).hexdigest(),'size':len(raw),'feh':z}
    if set(seen)!=METALS: raise ValueError(f'{system}: missing metallicities {sorted(METALS-set(seen))}; found {sorted(seen)}')
    print('PACK',system,len(seen),'raw members',flush=True)
    return {'source_url':BASE+p.name,'archive_sha256':sha(p),'archive_size':p.stat().st_size,'members':[seen[z] for z in sorted(seen)]}

def run(root):
    root=root.resolve()
    p=root/'BK5N_SBF08_MIST_RETURN.zip'; tmp=p.with_suffix('.zip.part')
    manifest={'status':'RAW_MIST_INPUTS_ONLY','version':'1.2','vvcrit':0.0,'alpha_fe':0.0,'feh':sorted(METALS),'systems':{}}
    # Acquire all archives first; completed files persist if one fails.
    paths={s:acquire(root,s) for s in SYSTEMS}
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as out:
        for s,p0 in paths.items(): manifest['systems'][s]=pack_one(p0,s,out)
        out.writestr('MIST_manifest.json',json.dumps(manifest,indent=2))
        out.write(Path(__file__).resolve(),Path(__file__).name)
        status=root/'BK5N_CMD_SBF07B'/'run_status_v3.json'
        if status.is_file(): out.write(status,'SBF07B_run_status_v3.json')
    with zipfile.ZipFile(tmp) as z:
        bad=z.testzip()
        if bad: raise ValueError('ZIP CRC error: '+bad)
    tmp.replace(p)
    print('RETURN',p.name,p.stat().st_size,'bytes',flush=True)

def selftest():
    import io
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'MIST_v1.2_vvcrit0.0_DECam.txz'
        with tarfile.open(p,'w:xz') as t:
            for z in sorted(METALS|{0.0}):
                name=f'MIST_v1.2_feh_{"m" if z<0 else "p"}{abs(z):.2f}_afe_p0.0_vvcrit0.0_DECam.iso.cmd'
                raw=b'# EEP log10_isochrone_age_yr initial_mass phase\n1 10 0.1 0\n'
                i=tarfile.TarInfo('grid/'+name);i.size=len(raw);t.addfile(i,io.BytesIO(raw))
        with zipfile.ZipFile(Path(d)/'test.zip','w') as out:
            r=pack_one(p,'DECam',out)
        assert len(r['members'])==len(METALS)
        assert select('MIST_v1.2_feh_m1.50_afe_p0.0_vvcrit0.4_DECam.iso.cmd','DECam') is None
    print('SBF08 acquisition/selection synthetic tests PASS (no live download)')

if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('mode',choices=['selftest','run']);a.add_argument('--root',type=Path,default=Path('.')); args=a.parse_args()
    selftest()
    if args.mode=='run':run(args.root)
