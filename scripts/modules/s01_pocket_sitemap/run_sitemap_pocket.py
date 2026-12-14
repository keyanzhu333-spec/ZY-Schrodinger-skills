import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

from pathlib import Path
import os, sys, shutil, time, tempfile, subprocess, argparse, json
import numpy as np
from schrodinger import structure as st
P = Path
mode = 'site'
p = argparse.ArgumentParser(description=_env.TARGET)
p.add_argument('--receptor', required=True, type=P)
p.add_argument('--skip-prep', action='store_true')
p.add_argument('--output-dir', required=True, type=P)
p.add_argument('--work-root', type=P, default=_env.work_root())
p.add_argument('--maxsites', type=int, default=5)
a = p.parse_args()
start = time.time()
out = a.output_dir.resolve()
if out.exists() and any(out.iterdir()):
    p.error('Choose an empty output directory')
root = a.work_root.resolve()
if not str(root).isascii() or ' ' in str(root):
    p.error('Choose ASCII --work-root without spaces')
root.mkdir(exist_ok=True, parents=True)
w = P(tempfile.mkdtemp(prefix=mode + '_', dir=root))
print('Working in', w, flush=True)
os.environ.update(OMP_NUM_THREADS='1', QT_QPA_PLATFORM='offscreen', MPLCONFIGDIR=str(w / 'mpl'))
rec = 'input' + a.receptor.suffix.lower()
shutil.copyfile(a.receptor, w / rec)
info = dict(protocol=mode, version=_env.suite_version(_env.require_root()), args=vars(a), steps=[])
os.chdir(w)

def read(f):
    return list(st.StructureReader(str(f)))

def run(exe, args):
    t = time.time()
    cmd = [str(_env.program(_env.require_root(), exe))] + args.split() + ['-WAIT']
    with open('jobs.log', 'a') as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0), check=True)
    info['steps'].append(dict(cmd=cmd, seconds=round(time.time() - t, 2)))

def heavy(m):
    return [b for b in m.atom if b.atomic_number > 1]

def site(n):
    run('sitemap', f'-j site -prot prepared_receptor.maegz -maxsites {n}')
    return sorted([m for m in read('site_out.maegz') if m.property.get('i_sitemap_size')], key=lambda m: -m.property.get('r_sitemap_SiteScore', 0))
raw = read(rec)[0]
co = getattr(a, 'cocrystal_res', None)
if rec.endswith('.pdb') and (not a.skip_prep):
    run('utilities/prepwizard', f'-propka_pH 7.4 -watdist 5.0 -rmsd 0.3 -f OPLS_2005 {rec} prep.maegz')
    raw = read('prep.maegz')[0]
r = raw.extract([b.index for b in raw.atom if b.pdbres.strip() not in ('HOH', 'WAT', co)])
if co and (not any((b.pdbres.strip() == co for b in raw.atom))):
    raise ValueError('Check prep ligand residue name')
r.write('prepared_receptor.maegz')
if not site(a.maxsites):
    raise ValueError('No pockets')
info['compute_seconds'] = round(time.time() - start, 2)
P('settings.json').write_text(json.dumps(info, default=str))
from analyze import report
report(out)
