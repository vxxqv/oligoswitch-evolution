from pathlib import Path
import hashlib
import json
import os
import sys
import time

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'dependencies'))
import requests

ROOT=Path(__file__).resolve().parent
API='https://www.ebi.ac.uk/Tools/services/rest/clustalo'
state_file=ROOT/'clustalo_job.json'
sequence=(ROOT/'extant_cs_proteins.fasta').read_text()
digest=hashlib.sha256(sequence.encode()).hexdigest()
if state_file.exists():
    state=json.loads(state_file.read_text())
    if state['input_sha256']!=digest:
        raise ValueError('Existing job used different input.')
else:
    email=os.environ['BIOINFORMATICS_EMAIL']
    parameters={'email':email,'sequence':sequence,'stype':'protein','outfmt':'fa','order':'input','iterations':'2','pim':'true'}
    response=requests.post(API+'/run',data=parameters,timeout=90)
    response.raise_for_status()
    state={'job_id':response.text.strip(),'input_sha256':digest,'parameters':{k:v for k,v in parameters.items() if k not in ['email','sequence']},'api':API}
    state_file.write_text(json.dumps(state,indent=2))
for attempt in range(60):
    response=requests.get(API+'/status/'+state['job_id'],timeout=60)
    response.raise_for_status()
    status=response.text.strip()
    print(status,flush=True)
    if status=='FINISHED':
        break
    if status not in ['RUNNING','PENDING','QUEUED']:
        raise RuntimeError(status)
    time.sleep(10)
else:
    raise TimeoutError('Job still pending; rerun to resume polling.')
response=requests.get(API+'/resulttypes/'+state['job_id'],timeout=60)
response.raise_for_status()
(ROOT/'clustalo_resulttypes.xml').write_text(response.text)
for result_type,filename in [('aln-fasta','cs_clustalo.fasta'),('pim','cs_clustalo_identity.txt'),('out','cs_clustalo_stdout.txt'),('sequence','cs_clustalo_submitted.fasta')]:
    response=requests.get(API+'/result/'+state['job_id']+'/'+result_type,timeout=90)
    if response.status_code==200:
        (ROOT/filename).write_bytes(response.content)
        state.setdefault('outputs',{})[result_type]={'file':filename,'sha256':hashlib.sha256(response.content).hexdigest()}
    else:
        state.setdefault('unavailable_outputs',{})[result_type]=response.status_code
state_file.write_text(json.dumps(state,indent=2))
print(json.dumps(state))
