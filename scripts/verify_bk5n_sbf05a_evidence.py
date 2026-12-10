"""Audit an explicitly exported SBF05A receipt, optionally compare archived JSON."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from lsbpipe.photometry.sbf_joint_statistics import audit_evidence


def compare_reference(report, reference):
    """Compare archived fields recursively; new evidence metadata is additive."""
    def compare(a,b,path):
        if isinstance(b,dict):
            if not isinstance(a,dict):
                raise ValueError(path)
            for k,v in b.items():
                compare(a[k],v,path+'.'+k)
        elif isinstance(b,list):
            if not isinstance(a,list) or len(a)!=len(b):
                raise ValueError(path)
            for i,(x,y) in enumerate(zip(a,b)):
                compare(x,y,path+f'[{i}]')
        elif isinstance(b,bool) or not isinstance(b,(int,float)):
            if type(a)!=type(b) or a!=b:
                raise ValueError(path)
        else:
            if isinstance(a,bool) or not isinstance(a,(int,float)):
                raise ValueError(path)
            np.testing.assert_allclose(a,b,rtol=2e-8,atol=2e-11,err_msg=path)
    compare(report,reference,'reference')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('report','evidence','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--reference',type=Path)
    a=p.parse_args()
    report=json.loads(a.report.read_text(encoding='utf-8'))
    sha=hashlib.sha256(a.evidence.read_bytes()).hexdigest()
    if report['evidence']['schema']!='DESIDERA_SBF05A_EVIDENCE_V1' or sha!=report['evidence']['sha256']:
        raise ValueError('Receipt schema or SHA256 mismatch')
    with np.load(a.evidence,allow_pickle=False) as receipt:
        result=audit_evidence(receipt,report)
    result.update(evidence_sha256=sha,report_sha256=hashlib.sha256(a.report.read_bytes()).hexdigest(),
                  reference_checked=False)
    if a.reference is not None:
        compare_reference(report,json.loads(a.reference.read_text(encoding='utf-8')))
        result.update(reference_checked=True,reference_sha256=hashlib.sha256(a.reference.read_bytes()).hexdigest())
    with a.output.open('x',encoding='utf-8') as f:
        json.dump(result,f,indent=2,allow_nan=False,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else x.item())
    print(result['status'],len(result['rows']),'fits; reference checked:',result['reference_checked'])


if __name__=='__main__':
    main()
