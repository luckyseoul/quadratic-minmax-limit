import datetime,hashlib,json,os,pathlib,subprocess,sys,time
base=pathlib.Path("/tmp/qml-branch-merge-20261113.Wo0UXp06"); repo=base/"repo"; out=base/"receipts"; out.mkdir(exist_ok=True)
py=str(base/"venv/bin/python")
manifest={str(p.relative_to(repo)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(repo.rglob("*")) if p.is_file() and "__pycache__" not in p.parts}
(out/"inputs.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
env.pop("FIRST",None); env.pop("SECOND_SIGN",None)
(repo/"evidence/branch_integration_20261113").mkdir(exist_ok=True)
def run(name,cmd,cwd=repo,timeout=600):
    tic=time.monotonic(); start=datetime.datetime.now(datetime.timezone.utc).isoformat()
    try:
        p=subprocess.run(cmd,cwd=cwd,env=env,capture_output=True,text=True,timeout=timeout)
        rc,stdout,stderr=p.returncode,p.stdout,p.stderr
    except subprocess.TimeoutExpired as e:
        rc,stdout,stderr=124,str(e.stdout or ""),str(e.stderr or "")
    record={"schema":"scoped_external_branch_check_v1","name":name,"started_utc":start,"elapsed_seconds":time.monotonic()-tic,"command":cmd,"cwd_relative":str(cwd.relative_to(repo)),"worker_budget":1,"timeout_seconds":timeout,"exit_code":rc,"stdout":stdout,"stderr":stderr,"input_manifest_sha256":hashlib.sha256((out/"inputs.json").read_bytes()).hexdigest(),"convergence_proved":False}
    with (out/(name+".json")).open("x") as f: json.dump(record,f,indent=2,sort_keys=True); f.write("\n")
    print(name,rc,record["elapsed_seconds"],flush=True)
    print(stdout[-5000:],stderr[-5000:],flush=True)
    if rc: raise SystemExit(rc)
run("b25_equivalence",[py,"-B","scripts/coherent_lift_sign_equivalence.py","--matrix","evidence/coherent_BI_lift_20260919/B25.txt","--output","evidence/branch_integration_20261113/b25_sign_equivalence.json"],timeout=120)
run("targeted_tests",[py,"-B","-m","pytest","-o","addopts=","-q","tests/test_parity_ceiling_note.py","tests/test_rom_law_note.py","tests/test_coherent_lift_input.py","tests/test_original_mo_status.py","--junitxml="+str(out/"targeted.xml")],timeout=600)
snapshot=repo/"evidence/quarantined_branch_work/speculative_conditional_notes"
run("conditional_evaluator",[py,"-B","-m","unittest","discover","-s","tests","-p","test_boolean_mean_update.py","-v"],cwd=snapshot,timeout=120)
run("conditional_scalar",[py,"-B","evidence/explicit_original_lower_20260915/check_constants.py"],cwd=snapshot,timeout=120)
run("compile_defect",["gcc","-O2","-Wall","-Wextra","scripts/parity_ceiling/defect.c","-o",str(base/"defect")],timeout=60)
for sign in ("1","-1"):
    env["SECOND_SIGN"]=sign
    run("c62_second_"+("plus" if sign=="1" else "minus"),[str(base/"defect"),"61","7","-1","3","1","12"],timeout=1200)
print("ALL_SCOPED_CHECKS_COMPLETE",flush=True)

