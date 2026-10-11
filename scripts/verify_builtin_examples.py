#!/usr/bin/env python3
"""Run under python -S to verify every built-in without site packages."""
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
from axiomlab.core import calculate,get_tools

if __name__=='__main__':
    examples=json.loads((ROOT/'apps/axiomlab/axiomlab/data/examples.json').read_text())
    examples.update(integral={'tool':'integrate_polynomial','coefficients':['1'],'lower':'0','upper':'1'},
        linear={'tool':'solve_linear','matrix':[['2']],'rhs':['4']},
        fit={'tool':'fit_polynomial','degree':1,'train':[{'source':'fit-a','x':'0','y':'3'},{'source':'fit-b','x':'1','y':'5'}],'heldout':[{'source':'check-a','x':'2','y':'7'},{'source':'check-b','x':'3','y':'9'}],'parents':{}},
        root={'tool':'root_bracket','coefficients':['-2','0','1'],'lower':'1','upper':'2','steps':40})
    seen=set()
    for name,spec in examples.items():
        report=calculate(spec);expected='REJECTED' if name=='calibration_reject' else 'VERIFIED'
        if report['status']!=expected:raise RuntimeError(f'{name}: {report["status"]} != {expected}')
        seen.add(spec['tool'])
    if seen!=set(get_tools()):raise RuntimeError('Unexercised built-ins: '+str(set(get_tools())-seen))
    if any(name.split('.')[0] in {'numpy','scipy','arviz','h5py'} for name in sys.modules):raise RuntimeError('Core loaded optional dependencies.')
    print(json.dumps({'examples':len(examples),'tools':len(seen),'site_packages_disabled':sys.flags.no_site==1,'checks':'PASS'}))
    if not sys.flags.no_site:raise RuntimeError('This gate requires python -S.')
