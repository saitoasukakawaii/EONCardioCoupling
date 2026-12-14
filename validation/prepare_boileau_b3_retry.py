#!/usr/bin/env python3
"""Prepare only the five failed B3 levels from the exact original archive.

No native calculation; never reuse an old partial trajectory as a new result.
The original physical input bytes and acceptance limits remain immutable.
"""
import argparse
import copy
import hashlib
import json
import pathlib
import re
import shutil
import tempfile
import zipfile

ARCHIVE_SHA = '3993ba85a4ae0415a32552732d4bf2dfe1cf7e22e51790bc8b07b635725e5f1c'
PLAN_SHA = 'a7712b9da2da8fbb99eecdf78b46e45664c2d4b95fae7cc30c9eff25addbfc4d'
QUAL_SHA = '046252d776830f4cdcbcc9cc09dd2e57928b7e40bf5a7f1263e13846514fede9'
ARTIFACT = 16747742085
RUN = 49273332580
LEVELS = ('space_coarse','space_medium','fine','time_coarse','time_medium')
INPUTS = ('case.yaml','network.yaml','inflow.dat')


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def dump(path, data):
    path.write_text(json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')


def prepare_retry(archive, root, revisions, exe_sha):
    archive = pathlib.Path(archive)
    root = pathlib.Path(root)
    need(not root.exists() and not root.is_symlink(),'new retry directory required')
    need(digest(archive)==ARCHIVE_SHA,'wrong failed B3 archive bytes')
    need(set(revisions)=={'coupling','cardio0d','cardio1d'} and
         all(re.fullmatch('[0-9a-f]{40}',v) for v in revisions.values()) and
         re.fullmatch('[0-9a-f]{64}',exe_sha),'invalid new build provenance')
    root.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        need(len(z.namelist())==len(set(z.namelist())) and
             sum(x.file_size for x in z.infolist())<128*1024**2,'ambiguous archive')
        def read(name, expected=None):
            raw=z.read(name)
            need(expected is None or sha(raw)==expected,'changed archived member '+name)
            return raw
        prior_raw=read('plan.json',PLAN_SHA);prior=json.loads(prior_raw)
        qual_raw=read('qualification.json',QUAL_SHA);qual=json.loads(qual_raw)
        need(prior['benchmark']==qual['benchmark']==3 and qual['status']=='fail' and
             qual['plan_sha256']==PLAN_SHA and set(prior['levels'])==set(qual['runs'])==set(LEVELS) and
             all(x['solver_exit']==1 and x['grid_status']=='not-run' and x['paper_status']=='not-run'
                 for x in qual['runs'].values()),'retry must target exactly the five failed B3 levels')
        need(all(revisions[k]==prior['source_revisions'][k] for k in ('cardio0d','cardio1d')) and
             revisions['coupling']!=prior['source_revisions']['coupling'] and
             exe_sha!=prior['executable_sha256'],'retry requires a new Coupling build with the same upstream pins')
        plan=copy.deepcopy(prior)
        plan['source_revisions']=dict(revisions);plan['executable_sha256']=exe_sha
        plan['recovery']={'source_run_id':RUN,'artifact_id':ARTIFACT,'archive_sha256':ARCHIVE_SHA,
                          'prior_plan_sha256':PLAN_SHA,'prior_qualification_sha256':QUAL_SHA,
                          'scope':'only failed B3 levels; exact original inputs and tolerances'}
        stage=pathlib.Path(tempfile.mkdtemp(prefix='.b3-retry-',dir=root.parent))
        try:
            def save(name, raw):
                target=stage/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw)
            save('prior/plan.json',prior_raw);save('prior/qualification.json',qual_raw)
            save('reference.csv',read('reference.csv',prior['reference_sha256']))
            save('reference_mapping.json',read('reference_mapping.json',prior['reference_mapping_sha256']))
            prov=read('author-derived.provenance.json',prior['author_provenance_sha256'])
            save('author-derived.provenance.json',prov)
            rec=read('author-receipt.json',json.loads(prov)['source_receipt_sha256'])
            save('author-receipt.json',rec)
            save('author-metadata.json',read('author-metadata.json',json.loads(rec)['metadata_sha256']))
            for level in LEVELS:
                p='inputs/'+level+'/';lp=prior['levels'][level]
                mapping_raw=read(p+'mapping.json',lp['mapping_sha256']);mapping=json.loads(mapping_raw)
                need(set(lp['input_sha256'])==set(INPUTS) and mapping['generated_inputs']==lp['input_sha256'],
                     'registered input binding differs')
                save(p+'mapping.json',mapping_raw)
                for name in INPUTS:save(p+name,read(p+name,lp['input_sha256'][name]))
                refs=mapping['references']
                need({x['file'] for x in refs}=={'mid-FVM.csv','mid-DCG.csv','mid-3D.csv'} and len(refs)==3,
                     'unexpected original B3 reference set')
                for r in refs:save(p+r['file'],read(p+r['file'],r['sha256']))
                effective=json.loads(read(p+'effective.json',lp['effective_sha256']))
                need(effective['source_revisions']==prior['source_revisions'] and
                     effective['executable_sha256']==prior['executable_sha256'] and
                     effective['mapping_sha256']==lp['mapping_sha256'] and
                     effective['inflow_sha256']==lp['input_sha256']['inflow.dat'],'old effective provenance mismatch')
                effective['source_revisions']=dict(revisions);effective['executable_sha256']=exe_sha
                dump(stage/(p+'effective.json'),effective)
                plan['levels'][level]['effective_sha256']=digest(stage/(p+'effective.json'))
            dump(stage/'plan.json',plan)
            need(not root.exists() and not root.is_symlink(),'retry directory appeared during preparation')
            stage.rename(root)
        finally:
            if stage.exists():shutil.rmtree(stage)
    return plan


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=pathlib.Path);p.add_argument('output',type=pathlib.Path)
    p.add_argument('--coupling',required=True);p.add_argument('--cardio0d',required=True);p.add_argument('--cardio1d',required=True)
    p.add_argument('--executable-sha256',required=True)
    a=p.parse_args()
    plan=prepare_retry(a.archive,a.output,{'coupling':a.coupling,'cardio0d':a.cardio0d,'cardio1d':a.cardio1d},a.executable_sha256)
    print(json.dumps({'status':'prepared-not-computed','levels':list(plan['levels']),'recovery':plan['recovery']},indent=2))
