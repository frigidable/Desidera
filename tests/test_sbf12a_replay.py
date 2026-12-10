import importlib.util
from pathlib import Path
import zipfile


def load():
    script = Path(__file__).resolve().parents[1]/'scripts'/'benchmark_bk5n_sbf12a_replay.py'
    if not script.is_file(): script = Path(__file__).with_name(script.name)
    spec = importlib.util.spec_from_file_location('sbf12a',script)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def test_locate_exact_renamed_inputs_and_duplicate_roots(tmp_path):
    m=load(); a=tmp_path/'renamed.zip'; b=tmp_path/'psf.zip'; j=tmp_path/'SBF05A copy.json'
    for p,n in ((a,'arrays.npz'),(b,'kernels.npz')):
        with zipfile.ZipFile(p,'w') as z:z.writestr(n,b'fixture')
    j.write_text('{}')
    expected={'sbf_inputs':(m.digest(a),'arrays.npz'),'psf_audit':(m.digest(b),'kernels.npz'),'reference':(m.digest(j),None)}
    r=m.locate([tmp_path,tmp_path],expected)
    assert r['status']=='READY_FOR_REPLAY' and r['scanned_files']==3
    assert r['missing']==[] and len(r['matches']['sbf_inputs'])==1
    assert not r['science_adopted']
    a.unlink()
    with zipfile.ZipFile(a,'w') as z:z.writestr('arrays.npz',b'wrong')
    r=m.locate([tmp_path],expected)
    assert r['missing']==['sbf_inputs'] and r['status']=='BLOCKED_MISSING_FROZEN_INPUTS'
    assert len(r['candidate_archives'])==2


def test_wrong_member_and_corrupt_zip(tmp_path):
    m=load(); a=tmp_path/'wrong.zip'; b=tmp_path/'broken.zip'
    with zipfile.ZipFile(a,'w') as z:z.writestr('wrong.npz',b'fixture')
    b.write_bytes(b'broken')
    r=m.locate([tmp_path],{'sbf_inputs':(m.digest(a),'arrays.npz')})
    assert r['missing']==['sbf_inputs'] and len(r['scan_errors'])==2
