"""Locate frozen BK5N inputs by SHA256; opt-in historical replay and receipt.

No downloads, no FITS changes, no new directories, no science adoption.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path
import subprocess
import sys
import zipfile

EXPECTED = {
    'sbf_inputs': ('aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8', 'arrays.npz'),
    'psf_audit': ('59166b2ecb6628f8782a090e89f86148f8e19f6600a36dd60885b7c40390662a', 'kernels.npz'),
    'reference': ('5c8fe7f9d0af85c87e05c19f5274782ab06c3810c59d0c9454db2d125c341dd9', None),
}


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def locate(roots, expected=EXPECTED):
    found = {k: [] for k in expected}
    scanned = set(); errors = []; candidates = []
    for root in roots:
        if not root.is_dir():
            errors.append({'path': str(root), 'error': 'Not a directory'})
            continue
        for p in root.rglob('*'):
            if p.suffix.lower() != '.zip' and not (p.suffix.lower() == '.json' and 'sbf05a' in p.name.lower()):
                continue
            try:
                p = p.resolve(strict=True)
                if p in scanned or not p.is_file():
                    continue
                scanned.add(p)
                sha = digest(p)
                for key, (want, member) in expected.items():
                    if sha != want:
                        continue
                    if member:
                        with zipfile.ZipFile(p) as z:
                            if z.namelist().count(member) != 1:
                                raise ValueError('Expected unique member '+member)
                    found[key].append(str(p))
                if p.suffix.lower() == '.zip':
                    with zipfile.ZipFile(p) as z:
                        members = [n for n in ('arrays.npz', 'kernels.npz') if n in z.namelist()]
                    if members:
                        candidates.append({'path': str(p), 'sha256': sha, 'members': members})
            except (OSError, ValueError, zipfile.BadZipFile) as exc:
                errors.append({'path': str(p), 'error': str(exc)})
    missing = [k for k,v in found.items() if not v]
    return dict(status='BLOCKED_MISSING_FROZEN_INPUTS' if missing else 'READY_FOR_REPLAY',
                science_adopted=False, distance_measured=False, scanned_files=len(scanned),
                matches=found, missing=missing, candidate_archives=candidates, scan_errors=errors,
                expected_sha256={k:v[0] for k,v in expected.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--search-root', type=Path, action='append', required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--execute', action='store_true')
    p.add_argument('--tag', default='BK5N_SBF12A', help='Unique output filename prefix for a retry')
    a = p.parse_args(); out = a.output_dir.resolve()
    if not out.is_dir(): p.error('Output directory must already exist')
    if not re.fullmatch(r'[A-Za-z0-9_-]{1,80}', a.tag): p.error('Invalid output tag')
    paths = {k:out/(a.tag+n) for k,n in dict(preflight='_preflight.json',
        report='_joint.json', evidence='_evidence.npz',
        audit='_audit.json', bundle='_RETURN.zip').items()}
    if any(v.exists() for v in paths.values()): p.error('Output exists; preserve it and use a different --tag')
    result = locate(a.search_root)
    with paths['preflight'].open('x',encoding='utf8') as f: json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2),flush=True)
    if not a.execute or result['missing']:
        return 2 if result['missing'] else 0
    selected = {k:Path(sorted(v)[0]) for k,v in result['matches'].items()}
    for k,v in selected.items():
        if digest(v) != EXPECTED[k][0]: raise ValueError('Input changed after preflight: '+k)
    ref = json.loads(selected['reference'].read_text(encoding='utf8'))
    if (ref['draws_per_brick'], ref['templates'], ref['seed'], len(ref['rows'])) != (128,96,70501,16):
        raise ValueError('Unexpected historical reference census')
    scripts = Path(__file__).resolve().parent
    subprocess.run([sys.executable,str(scripts/'benchmark_bk5n_sbf05a_joint.py'),
        '--sbf-inputs',str(selected['sbf_inputs']),'--psf-audit',str(selected['psf_audit']),
        '--draws','128','--templates','96','--output',str(paths['report']),
        '--evidence-output',str(paths['evidence'])],check=True)
    subprocess.run([sys.executable,str(scripts/'verify_bk5n_sbf05a_evidence.py'),
        '--report',str(paths['report']),'--evidence',str(paths['evidence']),
        '--reference',str(selected['reference']),'--output',str(paths['audit'])],check=True)
    # A bundle is produced only after successful reference and evidence audit.
    with zipfile.ZipFile(paths['bundle'],'x',compression=zipfile.ZIP_DEFLATED) as z:
        for key in ('preflight','report','evidence','audit'):
            z.write(paths[key],paths[key].name)
    print('REFERENCE_REPLAY_VERIFIED_NOT_ADOPTED',paths['bundle'],digest(paths['bundle']),flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
