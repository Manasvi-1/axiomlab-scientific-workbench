"""Two narrowly scoped behavioral comparisons against a real local checkout.

Run with a Python environment containing BootLoops dependencies:
  python scripts/compare_bootloops.py /path/to/bootloops
No upstream tracked files are modified. This is not a scientific benchmark.
"""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from axiomlab.core import calculate,classify_exception
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'tools'))
import mpmath as mp
from gatekeeper.heldout_cv import heldout_certify

mp.mp.dps=80
# Same six points for both tools. Linear real component; cubic imaginary one.
points={str(x):{0:mp.mpc(3+2*x,x**3)} for x in range(1,7)}
baseline=heldout_certify({'toy':points},{str(x):(mp.mpf(x),mp.mpf(0)) for x in range(1,7)},
    weight=0,basis_fn=lambda key,*_: [mp.mpf(1),mp.mpf(key)],basis_names=['1','x'],gate=30,dps=80)['toy']
def sample(x,role):return {'source':role+str(x),'x':str(x),'y':{'re':str(3+2*x),'im':str(x**3)}}
ours=calculate({'tool':'fit_polynomial','degree':1,'train':[sample(x,'fit') for x in [1,2]],
                'heldout':[sample(x,'check') for x in [3,4,5,6]],'parents':{}})
spec=importlib.util.spec_from_file_location('upstream_runner',root/'run_selftests.py')
runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner)
# Substitute an unrelated error for a data-gated package in memory only.
with tempfile.TemporaryDirectory() as tmp:
    fail=Path(tmp)/'failure.py';fail.write_text("raise RuntimeError('synthetic unrelated failure')\n")
    import shlex
    runner.MANIFEST['galois']={'cmd':shlex.quote(sys.executable)+' '+shlex.quote(str(fail)),'cwd':'root'}
    refusal=runner.run_pkg('galois','data-gated',5)
commit=subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()
output={'scope':'Two targeted behavior checks, not overall scientific superiority or equal-method numerical benchmarks.',
    'bootloops_commit':commit,'comparisons':[
        {'case':'nonlinear imaginary values with linear real values',
         'bootloops_default_real_only_cv_certified':baseline.certified,'axiomlab_full_complex_fit_status':ours['status'],
         'explanation':'BootLoops default CV intentionally projects onto the real part. AxiomLab checks both components; the fitting/check partitions also differ.'},
        {'case':'unexpected RuntimeError in data-gated task','bootloops_status':refusal['status'],
         'axiomlab_exception_status':classify_exception(RuntimeError('synthetic unrelated failure')),
         'explanation':'Upstream runner exercised through in-memory command substitution; AxiomLab classifier tested directly.'}]}
assert baseline.certified and ours['status']=='REJECTED'
assert refusal['status']=='REFUSED (by design)' and classify_exception(RuntimeError())=='ERROR'
print(json.dumps(output,indent=2))
