#!/usr/bin/env python3
"""Prior-predictive noise/glitch/model-mismatch laboratory, with finite intervals."""
import argparse
import json
import math
from pathlib import Path
import random
from statistics import NormalDist
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.gw import amplitude_posterior, fft, wilson
from axiomlab.runtime import source_fingerprint


def campaign(trials=512,seed=65537):
    n=64;fs=128;df=fs/n;bins=list(range(2,26))
    template=[math.cos(2*math.pi*5*j/n)+.4*math.sin(2*math.pi*10*j/n) for j in range(n)]
    h=[z/fs for z in fft(template)]
    base_psd=2/fs
    drift=[1+2*k/(n//2) for k in range(n)]
    names=['gaussian_calibrated','psd_drift_misspecified','psd_drift_corrected',
        'heavy_tail_unit_variance','aligned_transient_glitch','template_scale_mismatch']
    rows={name:{'covered':0,'errors':[],'posterior_widths':[]} for name in names}
    rng=random.Random(seed);z90=NormalDist().inv_cdf(.95)
    for _ in range(trials):
        truth=rng.gauss(0,1)
        white=[rng.gauss(0,1) for _ in range(n)]
        transformed=fft(white)
        colored=transformed[:]
        for k in range(1,n//2):
            colored[k]*=math.sqrt(drift[k]);colored[n-k]=colored[k].conjugate()
        colored=[x.real for x in fft(colored,inverse=True)]
        heavy=[rng.gauss(0,1)/math.sqrt(sum(rng.gauss(0,1)**2 for _ in range(3))) for _ in range(n)]
        glitch=1 if rng.random()<.25 else 0
        for name in names:
            noise=colored if name.startswith('psd_drift') else heavy if name.startswith('heavy_tail') else white
            amplitude=truth*1.2 if name=='template_scale_mismatch' else truth
            data=[amplitude*a+b+(glitch*a if name=='aligned_transient_glitch' else 0) for a,b in zip(template,noise)]
            d=[x/fs for x in fft(data)]
            psd=[base_psd*(drift[k] if name=='psd_drift_corrected' else 1) for k in range(n)]
            hh=4*df*math.fsum(abs(h[k])**2/psd[k] for k in bins)
            dh=4*df*math.fsum((d[k]*h[k].conjugate()).real/psd[k] for k in bins)
            mean,sigma,_=amplitude_posterior(hh,dh,0,1)
            row=rows[name];row['covered']+=abs(mean-truth)<=z90*sigma
            row['errors'].append(mean-truth);row['posterior_widths'].append(sigma)
    for name,row in rows.items():
        errors=row.pop('errors');widths=row.pop('posterior_widths')
        row.update(coverage=row['covered']/trials,coverage_wilson_95=wilson(row['covered'],trials),
            bias=math.fsum(errors)/trials,rmse=math.sqrt(math.fsum(x*x for x in errors)/trials),
            mean_posterior_sigma=math.fsum(widths)/trials)
    checks={
        'calibrated_nominal_coverage':rows['gaussian_calibrated']['coverage_wilson_95'][0]<=.9<=rows['gaussian_calibrated']['coverage_wilson_95'][1],
        'corrected_drift_nominal_coverage':rows['psd_drift_corrected']['coverage_wilson_95'][0]<=.9<=rows['psd_drift_corrected']['coverage_wilson_95'][1],
        'psd_negative_control':rows['psd_drift_misspecified']['coverage_wilson_95'][1]<.9,
        'glitch_negative_control':rows['aligned_transient_glitch']['coverage_wilson_95'][1]<.9,
        'waveform_negative_control':rows['template_scale_mismatch']['coverage_wilson_95'][1]<.9,
    }
    return {'schema_version':1,'seed':seed,'trials_per_case':trials,'nominal_coverage':.9,
        'implementation':source_fingerprint(),'cases':rows,'checks':checks,
        'scope':'Synthetic fixed-template amplitude. White time-domain draws, Fourier PSD drift, unit-variance Student-t(3) samples, aligned glitches and 20% template scaling mismatch. No real-detector false-alarm interpretation.'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',default='reports/uncertainty-laboratory.json');args=p.parse_args()
    report=campaign();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'checks':report['checks'],'coverage':{k:v['coverage'] for k,v in report['cases'].items()}}))
    return int(not all(report['checks'].values()))


if __name__=='__main__':raise SystemExit(main())
