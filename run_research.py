from pathlib import Path
import csv, hashlib, json, subprocess, sys, shutil, datetime
ROOT=Path(__file__).resolve().parent
EXPECTED_HASHES = {'forward_inputs.csv': 'c248d96a97064eef24c8582fd79a8c3a861b42344bdcc1ae9a048e7141f49465', 'historical_inputs.csv': '334151f2de22cb1b57ddaf34a6915572cf8913276f56ac9f4752976421f18ebe', 'census2011_inputs.csv': '27552edcdb240ed6f4406e2a065149997c43a2940f28ea528220df8b82362c34', 'census2011_demo.csv': '79e1bfa858df559af4e89b49732136f5f9b8eb2c725af04353de9e344b78e799'}
if sys.version_info < (3,10): raise RuntimeError('Python 3.10 or newer is required.')
out=ROOT/'results'; out.mkdir(exist_ok=True)
audit=[]
for name,expected in EXPECTED_HASHES.items():
    with (ROOT/name).open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    digest=hashlib.sha256(json.dumps(sorted(rows,key=lambda r:r['unit']),sort_keys=True,separators=(',',':')).encode()).hexdigest()
    if digest!=expected: raise ValueError('Input checksum mismatch: '+name)
    audit.append({'file':name,'rows':len(rows),'sha256':digest,'match':True})
    shutil.copyfile(ROOT/name,out/name)
(out/'input_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
(out/'run_manifest.json').write_text(json.dumps({'mode':'archived source-derived CSVs, not live download','run_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'python':sys.version},indent=2),encoding='utf-8')
for name in ['ccaa.py','census2011.py','allocate.py','inverse_comparisons.py','README.md']: shutil.copyfile(ROOT/name,out/name)
commands=[['ccaa.py'],['census2011.py'],['allocate.py','census2011_demo.csv','--house','824','--target','50','--output','operational_2011.csv'],['inverse_comparisons.py']]
with (out/'execution_log.txt').open('w',encoding='utf-8') as log:
    for cmd in commands:
        print('Running '+cmd[0]+' ...',flush=True)
        res=subprocess.run([sys.executable,*cmd],cwd=out,capture_output=True,text=True,encoding='utf-8',errors='replace')
        log.write('COMMAND: '+' '.join(cmd)+'\n'+res.stdout+'\n'+res.stderr+'\n'); log.flush()
        if res.returncode: raise RuntimeError('Experiment failed; see results/execution_log.txt')
        if cmd[0]=='allocate.py': (out/'operational_2011_summary.json').write_text(res.stdout,encoding='utf-8')
s=json.loads((out/'summary.json').read_text())
assert round(s['uniform_cumulative'],2)==65.20 and round(s['main_cumulative'],2)==31.75 and round(s['main_reduction'],2)==51.30
assert s['stress_cases']==173 and s['main_state_seats']+s['main_ut_seats']==824
with (out/'state_allocations.csv').open(encoding='utf-8') as f: rows=list(csv.DictReader(f))
assert len(rows)==36 and all(int(r['main_inverse50'])>=int(r['seats']) for r in rows)
print(json.dumps(s,indent=2))
print('SUCCESS. Results saved to:',shutil.make_archive(str(ROOT/'CCAA_offline_results'),'zip',out))
