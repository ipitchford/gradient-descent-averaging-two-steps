"""Insist on nonzero exits for the intended reasons under normal and optimized Python."""
from pathlib import Path
import subprocess
import sys
faults={'kernel':'kernel base failed','leading':'kernel linear failed',
        'rank':'row order','example':'example weight failed','slope':'kernel at cutoff failed','identity':'false objective normalization failed',
        'step':'steps must be positive','field':'outside supported field',
        'balance':'unbalanced values','negative':'negative multiplier',
        'rate':'matrix failed','output':'matrix failed'}
for opt in [[],['-O']]:
    for fault,needle in faults.items():
        cmd=[sys.executable,'-B',*opt,str(Path(__file__).with_name('verify.py')),'--fault',fault]
        p=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
        if p.returncode!=1 or needle not in p.stderr.splitlines()[-1]:
            raise RuntimeError((cmd,p.returncode,p.stdout,p.stderr))
        print('optimized' if opt else 'normal',fault,p.returncode,p.stderr.splitlines()[-1])
print('PASS',2*len(faults),'negative runs')
