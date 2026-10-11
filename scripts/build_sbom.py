#!/usr/bin/env python3
"""Deterministic CycloneDX 1.5 source/lock inventory, not a vulnerability verdict."""
import argparse
import hashlib
import json
from pathlib import Path
import re
ROOT=Path(__file__).resolve().parents[1]

def inventory():
    upstream=json.loads((ROOT/'UPSTREAM.lock.json').read_text());components=[]
    for source in upstream['snapshots']:
        components.append({'type':'library','bom-ref':'source:'+source['name'],'name':source['name'],'version':source['commit'],
            'externalReferences':[{'type':'vcs','url':source['url']}],
            'properties':[{'name':'axiomlab:source-path','value':source['path']},
                {'name':'axiomlab:pinned-files','value':str(len(source['files']))},
                {'name':'axiomlab:license-map','value':'THIRD_PARTY.md; component notices control'}]})
    packages={}
    locks=sorted(ROOT.glob('requirements*.lock'))+sorted((ROOT/'apps/axiomlab').glob('requirements*.lock'))
    for path in locks:
        for name,version in re.findall(r'^([A-Za-z0-9_.-]+)==([^\s\\]+)',path.read_text(),re.M):
            normalized=re.sub(r'[-_.]+','-',name).lower();key=(normalized,version)
            packages.setdefault(key,[]).append(path.relative_to(ROOT).as_posix())
    for (name,version),paths in sorted(packages.items()):
        components.append({'type':'library','bom-ref':f'pkg:pypi/{name}@{version}','name':name,'version':version,
            'purl':f'pkg:pypi/{name}@{version}',
            'properties':[{'name':'axiomlab:declared-in-locks','value':','.join(paths)},
                {'name':'axiomlab:scope','value':'declared optional or toolkit dependency; not necessarily installed'}]})
    for component in components:
        if component['name']=='lalsuite':component['licenses']=[{'license':{'id':'GPL-2.0-or-later'}}]
    return {'bomFormat':'CycloneDX','specVersion':'1.5','version':1,
        'metadata':{'component':{'type':'application','name':'AxiomLab','version':'0.12.0'},
            'properties':[{'name':'axiomlab:scope','value':'Pinned source snapshots and direct lock declarations. Not a resolved native-engine dependency graph, installed-environment inventory, license clearance or vulnerability scan.'},
                {'name':'axiomlab:source-lock-sha256','value':hashlib.sha256((ROOT/'UPSTREAM.lock.json').read_bytes()).hexdigest()}]},
        'components':components}

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',default='reports/sbom.cdx.json');args=p.parse_args()
    report=inventory();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'components':len(report['components']),'output':str(path)}))
if __name__=='__main__':main()
