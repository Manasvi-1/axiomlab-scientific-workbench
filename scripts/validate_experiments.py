#!/usr/bin/env python3
"""Exercise real waveform-to-filter bindings, checkpoint recovery and replay."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.experiments import run_experiment,replay_experiment,seal
from axiomlab.runtime import source_fingerprint

def campaign():
    manifest=json.loads((ROOT/'apps/axiomlab/examples/experiments/waveform-recovery.json').read_text())
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)/'checkpoint.json';first=run_experiment(manifest,output=out)
        checkpoint=json.loads(out.read_text());checkpoint['stages']=checkpoint['stages'][:1];checkpoint['status']='RUNNING';seal(checkpoint)
        recovered=run_experiment(manifest,checkpoint,out)
        checks={'pipeline_accepted':first['status']=='ACCEPTED','partial_checkpoint_recovered':recovered['status']=='ACCEPTED',
            'completed_replay':replay_experiment(recovered)['reproduced'],
            'cached_stage_preserved':first['stages'][0]==recovered['stages'][0]}
    return {'schema_version':1,'implementation':source_fingerprint(),'checks':checks,'receipt':recovered}

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',default='reports/experiment-validation.json');args=p.parse_args()
    report=campaign();out=Path(args.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report['checks']));return int(not all(report['checks'].values()))
if __name__=='__main__':raise SystemExit(main())
