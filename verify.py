#!/usr/bin/env python3
"""Replay in a fresh private subdirectory. No imports beyond the standard library."""
import argparse
from pathlib import Path
import tempfile, subprocess, os, shutil, json, sys

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
arg=argparse.ArgumentParser()
arg.add_argument('--lean',metavar='LEAN',help='Path to a Lean 4.0.0 executable')
arg.add_argument('--ubsan',action='store_true',help='Use undefined-behavior checks in C++')
arg.add_argument('--negative',action='store_true',help='Also reject deliberately damaged copies')
a=arg.parse_args()
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
if os.getenv('PYTHONOPTIMIZE'):
    raise RuntimeError('Unset PYTHONOPTIMIZE')
lean=None
if a.lean:
    lean=str(Path(shutil.which(a.lean) or a.lean).resolve(strict=True))
flags=['-std=c++17','-O2','-Wall','-Wextra']
if a.ubsan:
    flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
def run(cmd,expect=None,negative=None):
    r=subprocess.run(cmd,cwd=tmp,capture_output=True,text=True,timeout=40)
    output=r.stdout+r.stderr
    if negative:
        if not r.returncode or negative not in output:
            raise RuntimeError('Negative control did not fail as expected: '+output[:700])
        print('Rejected changed input:',cmd[-1].split('/')[-1],negative,flush=True)
        return
    print(output.strip(),flush=True) if output.strip() else None
    if r.returncode or (expect and expect not in output):
        raise RuntimeError('Check failed: '+cmd[0])
def compile_one(name):
    exe=tmp/(name+'.bin')
    run([os.getenv('CXX','g++'),*flags,name+'.cpp','-o',str(exe)])
    return str(exe)
with tempfile.TemporaryDirectory(dir=ROOT,prefix='replay-') as name:
    tmp=Path(name)
    os.environ['TMPDIR']=name
    for f in ('dual.json','points16.json','points15.json','proof15.json','check.py','check15.py',
              'robust.py','cover.cpp','independent.cpp','Disk15.lean','Disk16.lean'):
        shutil.copyfile(ROOT/f,tmp/f)
    for f in ('check.py','check15.py','robust.py'):
        run([sys.executable,'-B',f],expect='OK')
    for f,expected in [('cover','complete 63403 local 461'),('independent','complete 1107193 binary nodes, depth 113, local 473')]:
        run([compile_one(f)],expect=expected)
    if lean:
        run([lean,'--version'],expect='version 4.0.0')
        options=[lean,'-j1','-M','500','-t','8000000']
        for f in ('Disk15.lean','Disk16.lean'):
            run(options+[f],expect='does not depend on any axioms')
    if a.negative:
        f=tmp/'dual.json'
        obj=json.loads(f.read_text());obj[0]=[0]*36
        f.write_text(json.dumps(obj))
        run([sys.executable,'-B','check.py'],negative='AssertionError')
        f=tmp/'points15.json'
        obj=json.loads(f.read_text());obj['numerators'][1]=obj['numerators'][0]
        f.write_text(json.dumps(obj))
        run([sys.executable,'-B','check15.py'],negative='AssertionError')
        f=tmp/'independent.cpp'
        f.write_text(f.read_text().replace('372424,92836','373424,92836'))
        run([compile_one('independent')],negative='unresolved box')
        if lean:
            f=tmp/'Disk16.lean'
            f.write_text(f.read_text().replace('132269528621905129532202971703660441',
                                               '132269528621905129532202971703660442'))
            run(options+['Disk16.lean'],negative='error:')
print('All requested checks passed.')

