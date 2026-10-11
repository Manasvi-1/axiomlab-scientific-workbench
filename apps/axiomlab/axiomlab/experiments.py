"""Bounded experiment DAGs of built-in operations; no shell or plugin loading."""
import copy
import json
import math
import os
from pathlib import Path
import re
import tempfile
import time

from .core import InputError, canonical, digest, get_tools, get_fields
from .runtime import execute, read_json, replay, source_fingerprint

FORMAT='axiomlab-experiment-v1'
MAX_EXPERIMENT_BYTES=8*1024*1024
MAX_EXPERIMENT_NODES=262144
MAX_EXPERIMENT_DEPTH=48
GRAPH_POLICY={'version':2,'max_receipt_nodes':MAX_EXPERIMENT_NODES,'max_receipt_depth':MAX_EXPERIMENT_DEPTH,'max_stages':16,'max_total_seconds':120,
    'operations':'registered built-in tools only','scheduling':'sequential topological order',
    'acceptance':'explicit VERIFIED or deliberate REJECTED control',
    'integrity':'local SHA-256 consistency; no signature or trusted timestamp'}
IDENT=re.compile(r'[A-Za-z][A-Za-z0-9_-]{0,47}\Z')


def finite_timeout(value,maximum):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or not 0<value<=maximum:
        raise InputError(f'Timeout must be finite and within (0,{maximum}].')
    return value


def validate_manifest(manifest):
    if not isinstance(manifest,dict):raise InputError('Experiment manifest must be an object.')
    read_json(canonical(manifest),MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH)
    if set(manifest)-{'format','stages','total_timeout_seconds'} or manifest.get('format')!=FORMAT:
        raise InputError('Unsupported experiment format or fields.')
    stages=manifest.get('stages')
    if not isinstance(stages,list) or not 1<=len(stages)<=GRAPH_POLICY['max_stages']:
        raise InputError('An experiment requires 1..16 stages.')
    finite_timeout(manifest.get('total_timeout_seconds',60),120)
    by_id={}
    for stage in stages:
        if not isinstance(stage,dict) or set(stage)-{'id','request','needs','bindings','expected_status','timeout_seconds'}:
            raise InputError('Invalid stage fields.')
        ident=stage.get('id')
        if not isinstance(ident,str) or not IDENT.fullmatch(ident) or ident in by_id:
            raise InputError('Stage IDs must be unique bounded identifiers.')
        request=stage.get('request')
        if not isinstance(request,dict) or not isinstance(request.get('tool'),str) or request['tool'] not in get_tools():
            raise InputError('Each stage requires a registered built-in request.')
        if set(request)-get_fields()[request['tool']]:raise InputError('Unsupported stage request fields.')
        read_json(canonical(request))
        if stage.get('expected_status','VERIFIED') not in ('VERIFIED','REJECTED'):
            raise InputError('Acceptance must be VERIFIED or an explicit REJECTED control.')
        finite_timeout(stage.get('timeout_seconds',8),60)
        needs=stage.get('needs',[])
        if not isinstance(needs,list) or any(not isinstance(x,str) for x in needs) or len(set(needs))!=len(needs):
            raise InputError('needs must contain distinct stage identifiers.')
        bindings=stage.get('bindings',{})
        if not isinstance(bindings,dict) or len(bindings)>16:
            raise InputError('bindings must be an object with at most 16 fields.')
        for field,binding in bindings.items():
            if field not in get_fields()[request['tool']] or field=='tool' or not isinstance(binding,dict) or set(binding)!={'stage','path'}:
                raise InputError('Bindings cannot select code and must name a stage and result path.')
            path=binding['path']
            if not isinstance(binding['stage'],str) or binding['stage'] not in needs or not isinstance(path,list) or not 1<=len(path)<=8:
                raise InputError('Binding source must be a declared dependency with a bounded result path.')
            if any((not isinstance(x,str) or len(x)>64) and (type(x) is not int or not 0<=x<=32768) for x in path):
                raise InputError('Result paths require bounded string keys or nonnegative array indices.')
        by_id[ident]=stage
    if any(dep not in by_id or dep==ident for ident,s in by_id.items() for dep in s.get('needs',[])):
        raise InputError('Missing or self-referencing stage dependency.')
    ordered=[];pending=list(by_id)
    while pending:
        ready=[x for x in pending if set(by_id[x].get('needs',[]))<=set(ordered)]
        if not ready:raise InputError('Experiment dependency cycle detected.')
        for ident in ready:ordered.append(ident);pending.remove(ident)
    return [by_id[x] for x in ordered]


def resolve_request(stage,records):
    request=copy.deepcopy(stage['request'])
    for field,binding in stage.get('bindings',{}).items():
        try:
            value=records[binding['stage']]['receipt']['report']['result']
            for key in binding['path']:
                if isinstance(value,list) and type(key) is int:value=value[key]
                elif isinstance(value,dict) and isinstance(key,str):value=value[key]
                else:raise KeyError(key)
        except (KeyError,IndexError,TypeError) as exc:
            raise InputError('A binding names a missing or incompatible result path.') from exc
        request[field]=copy.deepcopy(value)
    read_json(canonical(request))
    return request


def seal(report):
    report['sha256']=digest({k:v for k,v in report.items() if k!='sha256'})
    read_json(canonical(report),MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH)
    return report


def save_checkpoint(path,report):
    target=Path(path)
    if target.is_symlink():raise InputError('Checkpoint cannot be a symlink.')
    target.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix='.axiomlab-checkpoint-',dir=target.parent)
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as stream:
            stream.write(canonical(seal(report))+'\n');stream.flush();os.fsync(stream.fileno())
        os.replace(name,target)
    finally:Path(name).unlink(missing_ok=True)


def validate_checkpoint(checkpoint,manifest,ordered,deadline):
    if not isinstance(checkpoint,dict) or checkpoint.get('sha256')!=digest({k:v for k,v in checkpoint.items() if k!='sha256'}):
        raise InputError('Experiment checkpoint digest mismatch.')
    if checkpoint.get('format')!=FORMAT or checkpoint.get('status') not in ('RUNNING','ACCEPTED','FAILED'):
        raise InputError('Invalid checkpoint format or state.')
    if checkpoint.get('manifest')!=manifest or checkpoint.get('manifest_sha256')!=digest(manifest):
        raise InputError('Checkpoint manifest differs.')
    if checkpoint.get('policy')!=GRAPH_POLICY or checkpoint.get('implementation')!=source_fingerprint():
        raise InputError('Checkpoint implementation or policy differs.')
    rows=checkpoint.get('stages')
    if not isinstance(rows,list) or len(rows)>len(ordered):raise InputError('Invalid checkpoint stage list.')
    records={};accepted=[];previous='0'*64
    for index,row in enumerate(rows):
        stage=ordered[index]
        if not isinstance(row,dict) or row.get('id')!=stage['id'] or row.get('previous_sha256')!=previous:
            raise InputError('Invalid checkpoint stage order or chain.')
        if row.get('sha256')!=digest({k:v for k,v in row.items() if k!='sha256'}):
            raise InputError('Checkpoint stage digest mismatch.')
        previous=row['sha256']
        if row.get('state')!='ACCEPTED':break
        if any(records.get(dep,{}).get('state')!='ACCEPTED' for dep in stage.get('needs',[])):
            raise InputError('Accepted checkpoint stage has unaccepted dependencies.')
        request=resolve_request(stage,records)
        receipt=row.get('receipt',{})
        if not isinstance(receipt,dict) or not isinstance(receipt.get('report'),dict):
            raise InputError('Checkpoint receipt must contain a report object.')
        report=receipt['report']
        if row.get('expected_status')!=stage.get('expected_status','VERIFIED'):
            raise InputError('Checkpoint acceptance declaration differs.')
        if receipt.get('request')!=request or report.get('input_sha256')!=digest(request) or report.get('status')!=stage.get('expected_status','VERIFIED'):
            raise InputError('Checkpoint stage input or acceptance mismatch.')
        # Reproduction is required before cached results can authorize another stage.
        remaining=deadline-time.monotonic()
        if remaining<=0:raise InputError('Checkpoint replay deadline exhausted.')
        if not replay(receipt,min(stage.get('timeout_seconds',8),remaining))['reproduced']:
            raise InputError('Cached stage cannot be reproduced.')
        accepted.append(copy.deepcopy(row));records[row['id']]=row
    return accepted


def run_experiment(manifest,checkpoint=None,output=None):
    ordered=validate_manifest(manifest)
    started=time.monotonic();budget=manifest.get('total_timeout_seconds',60)
    accepted=validate_checkpoint(checkpoint,manifest,ordered,started+budget) if checkpoint is not None else []
    report={'format':FORMAT,'manifest':copy.deepcopy(manifest),'manifest_sha256':digest(manifest),
        'implementation':source_fingerprint(),'policy':GRAPH_POLICY,'status':'RUNNING','stages':accepted}
    records={r['id']:r for r in accepted}
    previous=accepted[-1]['sha256'] if accepted else '0'*64
    if output and checkpoint is None and Path(output).exists():
        raise InputError('Existing checkpoint requires explicit resume.')
    if output:save_checkpoint(output,report)
    for stage in ordered[len(accepted):]:
        row={'id':stage['id'],'previous_sha256':previous,'expected_status':stage.get('expected_status','VERIFIED')}
        dependencies=stage.get('needs',[])
        if any(records[dep]['state']!='ACCEPTED' for dep in dependencies):
            row.update(state='BLOCKED',reason='A dependency did not meet its declared acceptance condition.')
        elif time.monotonic()-started>=budget:
            row.update(state='BLOCKED',reason='Experiment deadline exhausted.')
        else:
            try:
                request=resolve_request(stage,records)
                remaining=budget-(time.monotonic()-started)
                if remaining<=0:raise InputError('Experiment deadline exhausted during input resolution.')
                result=execute(request,min(stage.get('timeout_seconds',8),remaining))
                row['receipt']={'request':request,'report':result}
                row['state']='ACCEPTED' if result['status']==row['expected_status'] else 'FAILED'
            except InputError as exc:row.update(state='FAILED',reason=str(exc))
        row['sha256']=digest(row);previous=row['sha256']
        report['stages'].append(row);records[stage['id']]=row
        if output:save_checkpoint(output,report)
    report['status']='ACCEPTED' if all(r['state']=='ACCEPTED' for r in report['stages']) else 'FAILED'
    report['limits']='Local replay and consistency evidence, not authenticated history or unrestricted scientific proof.'
    seal(report)
    if output:save_checkpoint(output,report)
    return report


def replay_experiment(report):
    if not isinstance(report,dict):raise InputError('An experiment receipt must be an object.')
    manifest=report.get('manifest')
    ordered=validate_manifest(manifest)
    if report.get('status')!='ACCEPTED' or len(report.get('stages',[]))!=len(ordered):
        return {'reproduced':False,'reason':'Only complete accepted experiment receipts can replay.'}
    accepted=validate_checkpoint(report,manifest,ordered,time.monotonic()+manifest.get('total_timeout_seconds',60))
    return {'reproduced':len(accepted)==len(ordered),'stages':len(accepted),
        'reason':'All stage inputs, dependencies and semantic reports reproduced.'}
