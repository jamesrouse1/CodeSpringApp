"""Exercise the real worker with lightweight command substitutes."""
import json,os,subprocess,tempfile,unittest,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
class WorkerSettings(unittest.TestCase):
 def run_worker(self,profile='mouse',values=None):
  temp=tempfile.TemporaryDirectory();self.addCleanup(temp.cleanup);p=Path(temp.name);run=p/'run';run.mkdir();bin=p/'bin';bin.mkdir()
  (bin/'python').symlink_to(sys.executable)
  conda=p/'conda.sh';conda.write_text('conda() { :; }\n')
  tool=bin/'pyscenic';tool.write_text('''#!/usr/bin/python3
import sys,json,os
from pathlib import Path
with open(os.environ['CAPTURE'],'a') as h:h.write(json.dumps(sys.argv[1:])+'\\n')
if '--help' not in sys.argv:
 out=Path(sys.argv[sys.argv.index('--output')+1]) if '--output' in sys.argv else Path(sys.argv[sys.argv.index('-o')+1])
 out.write_text('cell,Grhl2(+)\\nc1,0.2\\n' if sys.argv[1]=='aucell' else 'fixture\\n')
''');tool.chmod(0o755)
  helper=p/'helper.py';helper.write_text('''import sys,gzip,os
if sys.argv[1]=='prepare_annotations':
 from pathlib import Path
 Path(sys.argv[3]).write_text('fixture')
if sys.argv[1]=='validate':
 with open(os.environ['VALIDATE_CAPTURE'],'a') as h:h.write(sys.argv[-1]+'\\n')
if sys.argv[1]=='activities':
 with gzip.open(sys.argv[3],'wt') as h:h.write('cell\\tGrhl2(+)\\nc1\\t0.2\\n')
''')
  source=p/'input.loom';source.write_text('fixture')
  env=dict(os.environ,PATH=str(bin)+':/usr/bin:/bin',CSL_SCENIC_CONDA_SH=str(conda),CSL_SCENIC_ENV='fixture',CAPTURE=str(p/'commands'),VALIDATE_CAPTURE=str(p/'rank'))
  args=[str(source),'tf','wide','motif',str(run),str(helper),'Rscript',profile]
  if profile!='custom':args+=['promoter']
  if values is not None:
   if profile=='custom':args+=['']
   args+=list(map(str,values))
  r=subprocess.run(['bash',str(ROOT/'bin/run-scrna-scenic'),*args],env=env,capture_output=True,text=True)
  calls=[json.loads(x) for x in (p/'commands').read_text().splitlines()] if (p/'commands').exists() else []
  return r,run,p,calls
 def check(self,profile,values,expected):
  r,run,p,calls=self.run_worker(profile,values);self.assertEqual(r.returncode,0,r.stderr+(run/'worker.log').read_text())
  ctx=next(x for x in calls if x[0]=='ctx' and '--output' in x)
  for key,val in zip(['--min_genes','--nes_threshold','--rank_threshold','--auc_threshold'],expected):self.assertEqual(float(ctx[ctx.index(key)+1]),val)
  self.assertTrue(all(float(x)==expected[2] for x in (p/'rank').read_text().splitlines()))
  self.assertIn('min_genes\t'+str(expected[0]),(run/'parameters.tsv').read_text())
  auc=next(x for x in calls if x[0]=='aucell');self.assertEqual(auc[auc.index('--auc_threshold')+1],'0.05')
 def test_standard_defaults(self):self.check('mouse',None,[20,3,5000,.05])
 def test_overrides(self):self.check('mouse',[10,2.5,3000,.1],[10,2.5,3000,.1])
 def test_custom_defaults(self):self.check('custom',None,[10,2.5,7500,.03])
 def test_custom_override_slot(self):self.check('custom',[12,2.8,4000,.06],[12,2.8,4000,.06])
 def test_invalid(self):
  r,run,p,calls=self.run_worker('mouse',[10,0,5000,.05]);self.assertNotEqual(r.returncode,0);self.assertFalse(any('--output' in x for x in calls))
if __name__=='__main__':unittest.main()
