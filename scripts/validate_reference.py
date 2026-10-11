#!/usr/bin/env python3
"""Run a declared mass/grid/distance matrix against optional LALSimulation."""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.reference import compare_waveform
from axiomlab.runtime import source_fingerprint


def campaign():
    rows=[]
    for a,b in [(1.4,1.4),(1.4,10),(10,10),(30,20),(60,5)]:
        for n in (128,256,512):
            for distance in (10,500):
                spec={'mass1_solar':a,'mass2_solar':b,'f_low_hz':20,'f_high_hz':60,
                      'samples':n,'sample_rate_hz':256,'distance_mpc':distance}
                rows.append(compare_waveform(spec))
    return {'schema_version':1,'status':'PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',
            'implementation':source_fingerprint(),'cases':rows,
            'scope':'30 declared nonspinning Newtonian waveform comparisons; no observational validity claim.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='reports/specialist-reference.json')
    args=parser.parse_args()
    report=campaign()
    path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':report['status'],'cases':len(report['cases']),
        'worst_complex_relative_error':max(r['comparison']['complex_relative_error'] for r in report['cases'])}))
    return int(report['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
