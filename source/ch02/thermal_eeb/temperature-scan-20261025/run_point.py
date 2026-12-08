"""MOSEK plus the same complete original-source 1e-7 audit at a prepared point."""
from pathlib import Path
import argparse,json,os,shutil,subprocess,sys,time,traceback
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;WORK=ROOT/'recheck-workpoint-20261024'
REPAIR=WORK/'mosek-repair-20261025';HPC=ROOT/'gmp-full-20261020/multicore/hpc'
FLAGS=dict(creationflags=subprocess.CREATE_NO_WINDOW) if os.name=='nt' else {}
DIRECTIONS=[('bosonic','lower'),('bosonic','upper'),('fermion','lower'),('fermion','upper'),('energy','upper'),('energy','lower')]


def read(path):return json.loads(Path(path).read_text())
def write(path,obj):
    path=Path(path);tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2));tmp.replace(path)


def main():
    p=argparse.ArgumentParser();p.add_argument('--point',type=Path,required=True)
    p.add_argument('--only',choices=[f'{o}-{d}' for o,d in DIRECTIONS]);p.add_argument('--max-attempts',type=int,default=3)
    a=p.parse_args();base=a.point.resolve();cfg=read(base/'point.json');channels=cfg['channels']
    from workspace_lock import acquire
    acquire(base,'solve')
    assert read(base/'status.json')['stage']=='prepared'
    resultpath=base/'results.json';report=read(resultpath) if resultpath.exists() else dict(cfg,records={},complete=False)
    def publish(stage,**kw):
        write(base/'run-status.json',dict(stage=stage,updated=time.strftime('%Y-%m-%d %H:%M:%S'),pid=os.getpid(),
                                        temperature=cfg['temperature'],channels=channels,**kw))
    def step(case,stage,command,artifact=None,allowed=(0,)):
        if artifact and Path(artifact).exists():return
        publish(stage,case=case.name)
        with (case/(stage+'.log')).open('w',encoding='utf-8') as log:
            r=subprocess.run([sys.executable,*map(str,command)],stdout=log,stderr=subprocess.STDOUT,**FLAGS)
        if r.returncode not in allowed:raise RuntimeError(f'{case.name} {stage}: exit {r.returncode}')
    try:
        for objective,direction in DIRECTIONS:
            key=f'{objective}-{direction}'
            if a.only and key!=a.only:continue
            if report['records'].get(key,{}).get('passed'):continue
            primary=100 if channels==139 and key in ['bosonic-upper','fermion-lower'] else 1
            scales=list(dict.fromkeys([primary,100,1,.01]))[:a.max_attempts]
            attempts=report['records'].get(key,{}).get('attempts',[])
            for scale in scales:
                case=base/'runs'/f'{key}-scale{str(scale).replace(".","p")}';case.mkdir(parents=True,exist_ok=True)
                seed=case/'seed';primal=case/'primal';dual=case/'dual';combined=case/'combined';lift=case/'lift';source=case/'original';polished=case/'source-normal'
                step(case,'solve',[WORK/'solve_workpoint.py','--workpoint',base,'--objective',objective,'--direction',direction,
                                  '--pivot','--objective-scale',scale,'--seconds','180','--output',seed],seed/f'{direction}-solver.json')
                if not (seed/f'{direction}-x.txt').exists():continue
                common=['--channels',channels,'--objective',objective,'--direction',direction,'--seed',seed,'--base',base]
                step(case,'primal-repair',[REPAIR/'repair_primal.py',*common,'--output',primal,'--rounds','40']+
                     (['--balanced'] if channels==139 else []),primal/f'{direction}-solver.json')
                target=read(primal/f'{direction}-solver.json')['objective_primal']
                step(case,'dual-repair',[REPAIR/'project_dual.py',*common,'--output',dual,'--target='+repr(target),'--iterations','300'],dual/f'{direction}-solver.json')
                combined.mkdir(exist_ok=True)
                for suffix,folder in [('x',primal),('w',dual),('lambda',dual)]:
                    src=folder/f'{direction}-{suffix}.txt';dst=combined/f'{direction}-{suffix}.txt'
                    if not dst.exists() or not os.path.samefile(src,dst):shutil.copy2(src,dst)
                solver=read(dual/f'{direction}-solver.json');solver.update(accepted=False,objective_primal=target,
                    temperature=cfg['temperature'],radius=cfg['radius'],joint_primal_dual_repair=True)
                write(combined/f'{direction}-solver.json',solver)
                step(case,'lift',[HPC/'lift_reuse_solution.py','--prepared',cfg['prepared'],'--source',combined,
                     '--output',lift,'--direction',direction,'--cache',cfg['cache'],'--face',cfg['face']],lift/f'{direction}-lift.json')
                step(case,'refine',[HPC/'refine_original_certificate.py','--source',lift,'--output',source,'--direction',direction,
                     '--dual-repair','lsmr','--data',cfg['data'],'--cache',cfg['cache'],'--face',cfg['face']],source/f'{direction}-refinement.json')
                # Repair the original adjoint before the costly high-precision audit.
                # A target is only a certificate search parameter; all original tests follow.
                auditdir=source
                if channels==139:
                    step(case,'source-polish',[REPAIR/'polish_source_dual.py','--channels',channels,'--source',source,
                         '--output',polished,'--direction',direction,'--cache',cfg['cache'],'--target='+repr(target),'--iterations','8'],polished/'history.json')
                    auditdir=polished
                step(case,'audit',[HPC/'audit_point.py','--output',auditdir,'--direction',direction,'--data',cfg['data'],
                     '--allow-nonoptimal-status','--complete-diagnostics'],auditdir/f'{direction}-audit.json',allowed=(0,3))
                audit=read(auditdir/f'{direction}-audit.json')
                assert audit['objective']==objective and audit['threshold']=='1e-7'
                assert audit['constraints_replayed']==(12839 if channels==51 else 51722)
                assert audit['cones_replayed']==(188 if channels==51 else 292)
                ai=read(auditdir/'model-summary.json');assert ai['temperature']==cfg['temperature'] and ai['radius']==cfg['radius']
                attempt=dict(scale=scale,audit_file=str(auditdir/f'{direction}-audit.json'),passed=audit['passed'],
                             accepted_bound=audit.get('accepted_bound'),objective_primal=audit['objective_primal'],
                             objective_dual=audit['objective_dual'],stationarity_max=audit['stationarity_max'],
                             absolute_gap=audit['absolute_gap'],primal_cones_pass=audit['primal_cones_pass'],dual_cones_pass=audit['dual_cones_pass'])
                attempts=[v for v in attempts if v['scale']!=scale]+[attempt]
                report['records'][key]=dict(attempt,attempts=attempts);write(resultpath,report)
                print(json.dumps(dict(temperature=cfg['temperature'],channels=channels,objective=key,**attempt)),flush=True)
                if audit['passed']:break
            report['complete']=all(report['records'].get(k,{}).get('passed',False) for k in [f'{o}-{d}' for o,d in DIRECTIONS]);write(resultpath,report)
        publish('finished',accepted=sum(r['passed'] for r in report['records'].values()),complete=report['complete'])
        requested=[a.only] if a.only else [f'{o}-{d}' for o,d in DIRECTIONS]
        if not all(report['records'].get(k,{}).get('passed',False) for k in requested):raise SystemExit(3)
    except Exception:
        publish('error',error=traceback.format_exc());raise


if __name__=='__main__':main()
