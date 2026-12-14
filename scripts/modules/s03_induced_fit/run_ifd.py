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
mode = 'ifd'
# Render from an existing result folder or append figures to the normal report.
sys.path.insert(0,str(P(__file__).resolve().parent))
from render_cns_3d import render as render_cns
if '--cns-only' in sys.argv:
    parser=argparse.ArgumentParser(description=_env.TARGET + ' · ' + 'Rebuild the CNS figures using an archived result directory')
    parser.add_argument('--cns-only',type=P,required=True)
    render_cns(parser.parse_args().cns_only,'ifd')
    sys.exit(0)
if '--report-only' in sys.argv:
    p = argparse.ArgumentParser(description=_env.TARGET)
    p.add_argument('--report-only', type=P, required=True)
    p.add_argument('--output-dir', type=P, required=True)
    args = p.parse_args()
    out = args.output_dir.resolve()
    if out.exists() and any(out.iterdir()):
        p.error('Choose empty output')
    os.chdir(args.report_only)
    if json.loads(P('settings.json').read_text())['protocol'] != mode:
        p.error('Wrong protocol')
    os.environ.update(QT_QPA_PLATFORM='offscreen', MPLCONFIGDIR=str(P.cwd() / 'mpl'))
    from analyze import report
    report(out)
    render_cns(out,mode)
    sys.exit(0)
p = argparse.ArgumentParser(description=_env.TARGET)
p.add_argument('--receptor', required=True, type=P)
p.add_argument('--skip-prep', action='store_true')
p.add_argument('--output-dir', required=True, type=P)
p.add_argument('--work-root', type=P, default=_env.work_root())
p.add_argument('--ligand', required=True)
p.add_argument('--poses', type=int, default=3)
q = p.add_mutually_exclusive_group()
for k in ('center', 'residues', 'cocrystal-res'):
    q.add_argument('--' + k)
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
if a.ligand.startswith('smiles:'):
    lig = 'l.smi'
    (w / lig).write_text(a.ligand[7:] + ' ligand\n')
else:
    lig = 'l' + P(a.ligand).suffix.lower()
    shutil.copyfile(a.ligand, w / lig)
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

def center(at):
    return np.mean([b.xyz for b in at], axis=0)

def fmt(x):
    return ','.join(('%.6f' % v for v in x))

def site(n):
    run('sitemap', f'-j site -prot prepared_receptor.maegz -maxsites {n}')
    return sorted([m for m in read('site_out.maegz') if m.property.get('i_sitemap_size')], key=lambda m: -m.property.get('r_sitemap_SiteScore', 0))
raw = read(rec)[0]
co = getattr(a, 'cocrystal_res', None)
if co:
    sel = [r for r in raw.residue if r.pdbres.strip() == co]
    if len(sel) != 1:
        raise ValueError('Expected one cocrystal residue')
    ref = raw.extract([b.index for b in sel[0].atom])
    ref.write('reference.maegz')
    xyz = center(heavy(ref))
if rec.endswith('.pdb') and (not a.skip_prep):
    run('utilities/prepwizard', f'-propka_pH 7.4 -watdist 5.0 -rmsd 0.3 -f OPLS_2005 {rec} prep.maegz')
    raw = read('prep.maegz')[0]
r = raw.extract([b.index for b in raw.atom if b.pdbres.strip() not in ('HOH', 'WAT', co)])
if co and (not any((b.pdbres.strip() == co for b in raw.atom))):
    raise ValueError('Check prep ligand residue name')
r.write('prepared_receptor.maegz')
if not co:
    if a.center:
        xyz = np.array(list(map(float, a.center.split(','))))
    elif a.residues:
        keys = set(a.residues.split(','))
        ats = [b for b in heavy(r) if f'{b.chain.strip()}:{b.resnum}' in keys]
        if len({(b.chain, b.resnum) for b in ats}) != len(keys):
            raise ValueError('Missing residue')
        xyz = center(ats)
    else:
        xyz = site(1)[0].getXYZ().mean(axis=0)
if len(xyz) != 3 or not np.isfinite(xyz).all():
    raise ValueError('Invalid center')
c = fmt(xyz)
info['center'] = c
if lig.endswith(('.smi', '.smiles')):
    src = '-ismi ' + lig
else:
    with st.StructureWriter('lig.mae') as wr:
        for m in read(lig):
            wr.append(m)
    src = '-imae lig.mae'
run('ligprep', src + ' -omae ligand.maegz -epik -ph 7.0 -pht 2.0')
P('fit.inp').write_text(f'INPUT_FILE prepared_receptor.maegz\n\nSTAGE GLIDE_DOCKING2\n  BINDING_SITE coords {c}\n  INNERBOX 10.0\n  OUTERBOX 25.0\n  LIGAND_FILE ligand.maegz\n  GRIDGEN_RECEP_VSCALE 0.5\n  DOCKING_LIG_VSCALE 0.5\n  DOCKING_PRECISION SP\n  DOCKING_POSES_PER_LIG {a.poses}\n\nSTAGE COMPILE_RESIDUE_LIST\n  DISTANCE_CUTOFF 5.0\n\nSTAGE PRIME_REFINEMENT\n  NUMBER_OF_PASSES 1\n\nSTAGE GLIDE_DOCKING2\n  BINDING_SITE ligand Z:999\n  INNERBOX 10.0\n  OUTERBOX 25.0\n  LIGAND_FILE ligand.maegz\n  LIGANDS_TO_DOCK existing\n  DOCKING_PRECISION SP\n  DOCKING_POSES_PER_LIG 1\n\nSTAGE SCORING\n  SCORE_NAME r_psp_IFDScore\n  TERM 1.0,r_i_glide_gscore,1\n  TERM 0.05,r_psp_Prime_Energy,2\n')
run('ifd', 'fit.inp -RETRIES 0 -SUBHOST localhost -NGLIDECPU 2 -NPRIMECPU 2')
if not any(P.cwd().glob('*-out.maegz')) and (not any(P.cwd().glob('*_ifd.maegz'))):
    raise RuntimeError('No IFD output. Check fit.log and jobs.log')
info['compute_seconds'] = round(time.time() - start, 2)
P('settings.json').write_text(json.dumps(info, default=str))
from analyze import report
report(out)
render_cns(out,mode)
