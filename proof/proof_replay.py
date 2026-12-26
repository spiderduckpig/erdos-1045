# /// script
# requires-python = ">=3.13"
# dependencies = []
# ///
"""Run the proof checks sequentially with uv and single-threaded numerical libraries."""
from pathlib import Path
import os,subprocess,sys,time
if not __debug__:raise RuntimeError('Assertions required')
if Path.cwd().resolve()!=Path(__file__).resolve().parent:raise RuntimeError('Run from the proof folder')
os.environ.pop("PYTHONOPTIMIZE",None)
for key in ("OPENBLAS","MKL","OMP","BLIS","NUMEXPR"):os.environ[key+"_NUM_THREADS"]="1"
os.environ["PYTHONDONTWRITEBYTECODE"]="1"
os.environ["PYTHONUTF8"]="1"
checks=[
    'sign_constants.py','box_tail.py','finite_box.py',
    'bridge_integer.py','bridge_polynomial.py','bridge_slots.py',
    'verify_even.py',
    'verify_bootstrap.py','near_check.py','frozen_verify.py','frozen_curve.py',
    'plain_verify.py','secant_inputs.py','secant_filter.py 34 128 2',
    'secant_words.py','secant_matrix.py 16 128 2','secant_root.py 16 128 2'
]
def run(check):
    print('>>>',check,flush=True)
    start=time.perf_counter()
    subprocess.run(['uv','run','--offline','--no-project','--managed-python','--python','3.14',*check.split()],check=True)
    print('PASS',check,round(time.perf_counter()-start,3),'s',flush=True)
if __name__=='__main__':
    if len(sys.argv)==2:run('proof_manifest.py '+sys.argv[1])
    for check in checks:run(check)
    if len(sys.argv)==2:run('proof_manifest.py '+sys.argv[1])
    print('Passed',len(checks),'verification programs')
