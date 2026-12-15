"""Exercise the real worker with lightweight command substitutes."""
import json,os,subprocess,tempfile,unittest,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
class WorkerSettings(unittest.TestCase):
 def fixture(self,profile='mouse',values=None):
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
if sys.argv[1]=='validate':
 with open(os.environ['VALIDATE_CAPTURE'],'a') as h:h.write(sys.argv[-1]+'\\n')
if sys.argv[1]=='count_regulon_rows':
 print(0 if os.environ.get('EMPTY_REGULONS') else 1)
if sys.argv[1]=='module_coverage':
 open(sys.argv[4],'w').write('tf\\nGrhl2\\n')
if sys.argv[1]=='activities':
 with gzip.open(sys.argv[3],'wt') as h:h.write('cell\\tGrhl2(+)\\nc1\\t0.2\\n')
''')
  (p/'scenic-consensus.py').write_text('''import os,sys
from pathlib import Path
if not os.environ.get('EMPTY_CONSENSUS'):
 (Path(sys.argv[1])/'consensus.gmt').write_text('Grhl2(+)\\tfixture\\tA\\n')
''')
  source=p/'input.loom';source.write_text('fixture')
  for name in ('tf','wide','motif','promoter'):
   (p/name).write_text('fixture\n')
  env=dict(os.environ,PATH=str(bin)+':/usr/bin:/bin',CSL_SCENIC_CONDA_SH=str(conda),CSL_SCENIC_ENV='fixture',CAPTURE=str(p/'commands'),VALIDATE_CAPTURE=str(p/'rank'))
  args=[str(source),str(p/'tf'),str(p/'wide'),str(p/'motif'),str(run),str(helper),'Rscript',profile]
  if profile!='custom':args+=[str(p/'promoter')]
  if values is not None:
   if profile=='custom':args+=['']
   args+=list(map(str,values))
  return run,p,env,args
 def run_worker(self,profile='mouse',values=None):
  run,p,env,args=self.fixture(profile,values)
  return self.launch(run,p,env,args)
 def launch(self,run,p,env,args):
  if (p/'commands').exists():
   (p/'commands').unlink()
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
 def test_coverage_stops_before_network_inference(self):
  run,p,env,args=self.fixture(values=[20,3,5000,.05])
  result,_,_,calls=self.launch(run,p,env,args+['coverage','1','0.8','Grhl2'])
  self.assertEqual(result.returncode,0,result.stderr)
  self.assertEqual((run/'stage').read_text().strip(),'Coverage complete')
  self.assertTrue((run/'coverage.tsv').is_file())
  self.assertFalse((run/'expression.loom').is_symlink())
  self.assertEqual(calls,[['ctx','--help']])
 def test_consensus_seeds_are_isolated_and_control_aucell_seed(self):
  run,p,env,args=self.fixture(values=[20,3,5000,.05])

  def launch(mode,**settings):
   result,_,_,calls=self.launch(run,p,dict(env,**settings),args+[mode,'3','0.8','Grhl2'])
   self.assertEqual(result.returncode,0,result.stderr)
   return calls

  def seed_for(calls,command):
   matching=next(call for call in calls if call[0]==command)
   return matching[matching.index('--seed')+1]

  baseline=launch('consensus-baseline')
  self.assertEqual(seed_for(baseline,'grn'),'777')
  self.assertEqual(seed_for(baseline,'aucell'),'777')
  self.assertEqual((run/'stage').read_text().strip(),'Consensus seeds')
  self.assertTrue((run/'seeds/777/module_coverage.tsv').is_file())
  self.assertFalse((run/'activities.tsv.gz').exists())
  second=launch('consensus-seed',SLURM_ARRAY_TASK_ID='1')
  self.assertEqual(seed_for(second,'grn'),'778')
  self.assertEqual(seed_for(second,'aucell'),'777')
  self.assertTrue((run/'seeds/778/activities.tsv.gz').is_file())
  third=launch('consensus-seed',SLURM_ARRAY_TASK_ID='2',EMPTY_REGULONS='1')
  self.assertEqual(seed_for(third,'grn'),'779')
  self.assertFalse(any(call[0]=='aucell' for call in third))
  self.assertEqual((run/'seeds/779/stage').read_text().strip(),'Complete')
  self.assertEqual((run/'stage').read_text().strip(),'Consensus seeds')
  aggregate=launch('consensus-aggregate')
  self.assertEqual(seed_for(aggregate,'aucell'),'777')
  self.assertTrue((run/'activities.tsv.gz').is_file())
  self.assertEqual((run/'stage').read_text().strip(),'Complete')
 def test_empty_consensus_publishes_terminal_status_without_activities(self):
  run,p,env,args=self.fixture(values=[20,3,5000,.05])
  result,_,_,calls=self.launch(run,p,dict(env,EMPTY_CONSENSUS='1'),args+['consensus-aggregate','2','0.8',''])
  self.assertEqual(result.returncode,0,result.stderr)
  self.assertEqual((run/'stage').read_text().strip(),'No stable regulons')
  self.assertFalse((run/'activities.tsv.gz').exists())
  self.assertFalse(calls)
if __name__=='__main__':unittest.main()
