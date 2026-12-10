"""Run the opt-in SBF10B synthetic calibration; no input downloads."""
import argparse
import json
from pathlib import Path
from benchmark_bk5n_sbf05a_joint import estimator
from lsbpipe.photometry.sbf_calibration import run_calibration


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--draws',type=int,default=128)
    p.add_argument('--seed',type=int,default=100210)
    p.add_argument('--shrink',type=float,default=.1)
    p.add_argument('--pilot',action='store_true')
    a=p.parse_args()
    if a.output.exists():
        p.error('Output exists; choose a new name')
    report=run_calibration(estimator,draws=a.draws,seed=a.seed,pilot=a.pilot,shrink=a.shrink)
    with a.output.open('x',encoding='utf-8') as f:
        json.dump(report,f,indent=2,allow_nan=False)
    print(report['status'],report['cases'],'truths,',len(report['rows']),'rows')


if __name__=='__main__':
    main()
