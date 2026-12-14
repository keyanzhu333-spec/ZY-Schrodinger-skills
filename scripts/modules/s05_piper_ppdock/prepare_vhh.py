"""Split a single-chain VHH/antigen crystal for a *bound* redocking benchmark."""

import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

from pathlib import Path as P
import argparse,os,sys,subprocess,json,time,shutil,hashlib
p=argparse.ArgumentParser(description=_env.TARGET + ' · ' + __doc__)
p.add_argument('pdb',type=P)
p.add_argument('work',type=P)
p.add_argument('--vhh',default='A')
p.add_argument('--ag',default='B')
p.add_argument('--trim',nargs='*',default=[],help='Incomplete terminal residues, e.g. A:1')
p.add_argument('--rotations',type=int,default=3000)
a=p.parse_args()
s=_env.require_root()
script=P(__file__).resolve().with_name('run_piper_ppdock.py')
w=a.work.resolve()
assert w.as_posix().isascii() and ' ' not in str(w) and len(a.vhh)==len(a.ag)==1 and a.vhh!=a.ag
w.mkdir(parents=True,exist_ok=False)
src=a.pdb.read_bytes()
assert src.count(b'\nMODEL ')<=1
(w/'reference.pdb').write_bytes(src)
os.chdir(w)
m=dict(source=a.pdb.name,sha256=hashlib.sha256(src).hexdigest(),trim=a.trim,vhh=a.vhh,ag=a.ag,commands=[])
def call(tag,*args):
    cmd=list(map(str,args))
    t=time.monotonic()
    with open(tag+'.stdout','wb') as f:
        r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
    m['commands'].append(dict(cmd=cmd,rc=r.returncode,seconds=round(time.monotonic()-t,2)))
    P('prep.json').write_text(json.dumps(m,indent=2))
    r.check_returncode()
for ch in (a.vhh,a.ag):
    atoms=[r[:16]+' '+r[17:] for r in src.decode('ascii').splitlines() if r.startswith('ATOM  ') and r[21]==ch and r[16] in ' A' and ch+':'+r[22:27].strip() not in a.trim]
    assert atoms
    P(ch+'.pdb').write_text('\n'.join(atoms)+'\nEND\n')
    call(ch,_env.program(s, 'utilities/prepwizard'),ch+'.pdb',ch+'.maegz','-disulfides','-fillsidechains','-addOXT','-noepik','-noprotassign','-norefine','-HOST','localhost','-WAIT')
    call('convert'+ch,_env.program(s, 'utilities/structconvert'),ch+'.maegz','prep'+ch+'.pdb')
    # Prime appends rebuilt residues. Restore sequence order before CDR detection and PIPER.
    path=P('prep'+ch+'.pdb')
    order=list(dict.fromkeys(line[22:27] for line in atoms))
    lines=[l for l in path.read_text().splitlines() if l.startswith('ATOM  ')]
    lines.sort(key=lambda l:order.index(l[22:27]))
    assert [l[22:27] for l in lines if l[12:16].strip()=='CA']==order
    path.write_text('\n'.join(l[:6]+f'{n:5}'+l[11:] for n,l in enumerate(lines,1))+'\nEND\n')
call('cdr',_env.program(s, 'run'),_env.component(s, 'bioluminate', 'report_cdr.py'),'-csvfile','cdr.csv','-scheme','Chothia','prep'+a.vhh+'.pdb')
call('dock',_env.program(s, 'run'),script,'--receptor','prep'+a.vhh+'.pdb','--ligand','prep'+a.ag+'.pdb','--receptor-chains',a.vhh,'--ligand-chains',a.ag,'--rotations',a.rotations,'--poses',10,'--antibody','--scratch',w,'--output-dir',w/'result')
