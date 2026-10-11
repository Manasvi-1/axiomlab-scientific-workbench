import argparse
import json
from pathlib import Path
import sys
from .runtime import execute,read_file,replay,MAX_RECEIPT_BYTES
from .server import serve
from .store import Store
from .anchors import create_anchor, verify_anchor


def main():
    parser=argparse.ArgumentParser(prog='axiomlab')
    sub=parser.add_subparsers(dest='command',required=True)
    web=sub.add_parser('serve');web.add_argument('--port',type=int,default=8765);web.add_argument('--db',default='axiomlab-data.sqlite3')
    run=sub.add_parser('run');run.add_argument('file');run.add_argument('--out');run.add_argument('--timeout',type=float,default=8)
    verify=sub.add_parser('replay');verify.add_argument('file')
    audit=sub.add_parser('audit');audit.add_argument('--db',default='axiomlab-data.sqlite3')
    anchor=sub.add_parser('anchor');anchor.add_argument('--db',default='axiomlab-data.sqlite3');anchor.add_argument('--out',required=True)
    va=sub.add_parser('verify-anchor');va.add_argument('--db',default='axiomlab-data.sqlite3');va.add_argument('--anchor',required=True)
    imp=sub.add_parser('import-gwosc',help='Import a bounded local GWOSC HDF5 window')
    imp.add_argument('file');imp.add_argument('--source-url',required=True)
    imp.add_argument('--sha256',required=True);imp.add_argument('--offset-samples',type=int,required=True)
    imp.add_argument('--samples',type=int,default=512);imp.add_argument('--out',required=True)
    sub.add_parser('capabilities',help='Inspect versioned built-in tool contracts')
    graph=sub.add_parser('experiment',help='Run a bounded, replayable experiment graph')
    graph.add_argument('file');graph.add_argument('--out',required=True);graph.add_argument('--resume',action='store_true')
    er=sub.add_parser('replay-experiment');er.add_argument('file')
    args=parser.parse_args()
    try:
        if args.command=='serve':serve(args.port,args.db);return 0
        if args.command=='capabilities':
            from .capabilities import capabilities
            print(json.dumps(capabilities(),indent=2));return 0
        if args.command in ('experiment','replay-experiment'):
            from .experiments import MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH,run_experiment,replay_experiment
            source=read_file(args.file,MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH)
            if args.command=='experiment':
                checkpoint=read_file(args.out,MAX_EXPERIMENT_BYTES,MAX_EXPERIMENT_NODES,MAX_EXPERIMENT_DEPTH) if args.resume else None
                result=run_experiment(source,checkpoint,args.out)
                print(json.dumps({'status':result['status'],'stages':len(result['stages']),'sha256':result['sha256'],'output':args.out}))
                return int(result['status']!='ACCEPTED')
            result=replay_experiment(source);print(json.dumps(result));return int(not result['reproduced'])
        if args.command=='import-gwosc':
            from .gwosc_import import import_file
            spec=import_file(args.file,args.source_url,args.sha256,args.offset_samples,args.samples)
            # Exclusive creation keeps an existing request or the input HDF5 intact.
            with Path(args.out).open('x',encoding='utf-8') as stream:
                stream.write(json.dumps(spec,indent=2,allow_nan=False)+'\n')
            print(json.dumps({'output':args.out,'payload_sha256':spec['payload_sha256']}));return 0
        if args.command=='run':
            spec=read_file(args.file)
            report=execute(spec,args.timeout);result={'request':spec,'report':report}
            code=0 if report['status']=='VERIFIED' else 1
        elif args.command=='replay':result=replay(read_file(args.file,MAX_RECEIPT_BYTES));code=0 if result['reproduced'] else 1
        elif args.command=='audit':result=Store(args.db).audit();code=0 if result['ok'] else 1
        elif args.command=='anchor':result=create_anchor(args.db,args.out);code=0
        else:result=verify_anchor(args.db,args.anchor);code=0 if result['verified'] else 1
        text=json.dumps(result,indent=2,allow_nan=False)
        if getattr(args,'out',None):Path(args.out).write_text(text+'\n')
        else:print(text)
        return code
    except (ValueError,OSError) as exc:
        print(json.dumps({'error':str(exc)}),file=sys.stderr);return 2


if __name__=='__main__':raise SystemExit(main())
