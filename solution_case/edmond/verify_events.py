"""Verify deposited MP event arrays and their relation to source workbooks."""

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
BASE=ROOT.parents[1]
sys.path.insert(0,str(BASE/'dependencies'))
import numpy as np
import openpyxl
from scipy.stats import wasserstein_distance,ks_2samp

TOLERANCE_KDA=1e-9


def write(path,rows):
    if not rows:return
    with path.open('w',encoding='utf-8',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def ordered_subset(small,large):
    if not len(small) or not len(large) or len(small)>len(large):return None
    if not np.isfinite(small).all() or not np.isfinite(large).all():return None
    possible=np.flatnonzero(np.abs(large-small[0])<=TOLERANCE_KDA)
    if not len(possible):return None
    position=0;indices=[]
    for value in small:
        while position<len(large) and abs(large[position]-value)>TOLERANCE_KDA:position+=1
        if position==len(large):return None
        indices.append(position);position+=1
    return np.asarray(indices)


def main():
    metadata=json.loads((ROOT.parent/'edmond_metadata.json').read_text(encoding='utf-8-sig'))
    files=metadata['data']['latestVersion']['files']
    requested=[entry['dataFile'] for entry in files if entry['dataFile']['filename'].startswith('MP_') and entry['dataFile']['filename'].endswith('.csv')]
    arrays={};inventory=[];receipts=[];calibrations=[];selections=[]
    for source in requested:
        name=source['filename'];path=ROOT/'raw'/name
        raw=path.read_bytes()
        expected=source['checksum']['value'].lower().zfill(32)
        assert hashlib.md5(raw).hexdigest()==expected
        assert len(raw)==source['filesize']
        receipt=json.loads((ROOT/'receipts'/f"{source['id']}.json").read_text(encoding='utf-8-sig'))
        assert hashlib.sha256(raw).hexdigest()==receipt['sha256']
        receipts.append(receipt)
        with path.open(encoding='utf-8-sig') as handle:header=next(csv.reader(handle))
        footer=[line.lstrip('# ').strip() for line in raw.decode('utf-8-sig').splitlines() if line.startswith('#')]
        values=np.loadtxt(path,delimiter=',',skiprows=1,ndmin=2)
        assert len(header)==values.shape[1]
        data={key:values[:,j] for j,key in enumerate(header)}
        masses=data['masses_kDa'];contrasts=data['contrasts']
        finite=np.isfinite(masses)&np.isfinite(contrasts)
        if finite.any():
            design=np.column_stack((contrasts[finite],np.ones(finite.sum())))
            slope,intercept=np.linalg.lstsq(design,masses[finite],rcond=None)[0]
            residual=masses[finite]-design@np.array([slope,intercept])
        else:
            slope=intercept=None;residual=np.array([])
        arrays[name]=data
        for sign,mask in [('negative_contrast',contrasts<0),('positive_contrast',contrasts>0)]:
            indices=finite&mask
            if indices.sum()<2:continue
            design=np.column_stack((contrasts[indices],np.ones(indices.sum())))
            coefficient=np.linalg.lstsq(design,masses[indices],rcond=None)[0]
            error=masses[indices]-design@coefficient
            calibrations.append({'source_filename':name,'contrast_sign':sign,'events':int(indices.sum()),
                                 'slope_kda_per_contrast':float(coefficient[0]),'intercept_kda':float(coefficient[1]),
                                 'maximum_residual_kda':float(np.max(np.abs(error))),
                                 'opposite_mass_and_contrast_sign':int((masses[indices]*contrasts[indices]<0).sum()),
                                 'meaning':'empirical reconstruction of stored calibration; no independent calibrant validation'})
        for selection,mask in [('all_exported_events',np.ones(len(masses),dtype=bool)),
                               ('source_selected',data['selections']!=0),('source_deselected',data['selections']==0),
                               ('all_positive_events',masses>0),
                               ('source_selected_positive',(data['selections']!=0)&(masses>0)),
                               ('source_deselected_positive',(data['selections']==0)&(masses>0))]:
            values=masses[mask];valid_values=values[np.isfinite(values)]
            selections.append({'source_filename':name,'selection':selection,'events':int(mask.sum()),
                               'finite_mass_events':len(valid_values),'negative_mass_events':int((values<0).sum()),
                               'positive_mass_events':int((values>0).sum()),
                               'median_mass_kda':float(np.median(valid_values)) if len(valid_values) else None,
                               'p05_mass_kda':float(np.quantile(valid_values,.05)) if len(valid_values) else None,
                               'p95_mass_kda':float(np.quantile(valid_values,.95)) if len(valid_values) else None,
                               'frame_min':float(data['frame_indices'][mask].min()) if mask.any() else None,
                               'frame_max':float(data['frame_indices'][mask].max()) if mask.any() else None})
        inventory.append({'file_id':source['id'],'source_filename':name,'bytes':len(raw),'source_md5':expected,
                          'sha256':receipt['sha256'],'rows':len(masses),'fields':';'.join(header),
                          'nonfinite_mass':int((~np.isfinite(masses)).sum()),'nonpositive_mass':int((masses<=0).sum()),
                          'selection_value_counts':json.dumps(dict(Counter(map(str,data['selections']))),sort_keys=True),
                          'finite_mass_min_kda':float(masses[np.isfinite(masses)].min()) if np.isfinite(masses).any() else None,
                          'finite_mass_max_kda':float(masses[np.isfinite(masses)].max()) if np.isfinite(masses).any() else None,
                          'frame_min':float(data['frame_indices'].min()),'frame_max':float(data['frame_indices'].max()),
                          'source_software_footer':json.dumps(footer),
                          'mass_vs_contrast_slope':float(slope) if slope is not None else None,'mass_vs_contrast_intercept':float(intercept) if intercept is not None else None,
                          'pooled_sign_linear_max_residual_kda':float(np.max(np.abs(residual))) if len(residual) else None,
                          'fit_error_min':float(data['fit_errors'].min()),'fit_error_max':float(data['fit_errors'].max()),
                          'diffblur_error_values':json.dumps(np.unique(data['diffblur_errors']).tolist())})
    (ROOT/'download_manifest.json').write_text(json.dumps(receipts,indent=2),encoding='utf-8')
    write(ROOT/'event_file_inventory.csv',inventory)
    write(ROOT/'signed_calibration_reconstruction.csv',calibrations)
    write(ROOT/'source_selection_summary.csv',selections)
    software_versions={row['source_filename']:json.loads(row['source_software_footer'])[0].split(';')[1].strip() for row in inventory}
    with (ROOT.parent/'results/trace_inventory.csv').open(encoding='utf-8',newline='') as handle:
        traces=list(csv.DictReader(handle))
    workbook_arrays=defaultdict(list)
    with gzip.open(ROOT.parent/'results/particles.csv.gz','rt',encoding='utf-8',newline='') as handle:
        for row in csv.DictReader(handle):workbook_arrays[row['trace_id']].append(float(row['mass_kda']))
    matches=[];unmatched=[]
    for trace in traces:
        mass=np.asarray(workbook_arrays[trace['trace_id']]);found=[]
        for filename,data in arrays.items():
            source=data['masses_kDa']
            variants=[('all_events',source),('selected_events',source[data['selections']!=0]),('positive_events',source[source>0])]
            for selection,values in variants:
                if len(values)!=len(mass):continue
                if np.allclose(values,mass,rtol=0,atol=TOLERANCE_KDA):
                    found.append({'trace_id':trace['trace_id'],'workbook_label':trace['source_label'],
                                  'construct_label':trace['construct_label'],'stratum':trace['stratum'],'condition':trace['condition'],
                                  'source_filename':filename,'match':'complete_ordered','source_selection':selection,
                                  'workbook_events':len(mass),'source_events':len(source),
                                  'exact_float_equality':bool(np.array_equal(values,mass)),
                                  'maximum_difference_kda':float(np.max(np.abs(values-mass))),
                                  'source_indices_first':0,'source_indices_last':len(values)-1})
                    break
                if np.allclose(np.sort(values),np.sort(mass),rtol=0,atol=TOLERANCE_KDA):
                    found.append({'trace_id':trace['trace_id'],'workbook_label':trace['source_label'],
                                  'construct_label':trace['construct_label'],'stratum':trace['stratum'],'condition':trace['condition'],
                                  'source_filename':filename,'match':'complete_reordered','source_selection':selection,
                                  'workbook_events':len(mass),'source_events':len(source),
                                  'exact_float_equality':bool(np.array_equal(np.sort(values),np.sort(mass))),
                                  'maximum_difference_kda':float(np.max(np.abs(np.sort(values)-np.sort(mass)))),
                                  'source_indices_first':None,'source_indices_last':None})
                    break
        if not found:
            for filename,data in arrays.items():
                source=data['masses_kDa']
                ids=ordered_subset(mass,source)
                if ids is not None:
                    found.append({'trace_id':trace['trace_id'],'workbook_label':trace['source_label'],
                                  'construct_label':trace['construct_label'],'stratum':trace['stratum'],'condition':trace['condition'],
                                  'source_filename':filename,'match':'ordered_subset','source_selection':'identified_by_mass',
                                  'workbook_events':len(mass),'source_events':len(source),
                                  'exact_float_equality':bool(np.array_equal(source[ids],mass)),
                                  'maximum_difference_kda':float(np.max(np.abs(source[ids]-mass))),
                                  'source_indices_first':int(ids[0]),'source_indices_last':int(ids[-1])})
        matches.extend(found)
        if not found:unmatched.append(trace)
    write(ROOT/'workbook_source_matches.csv',matches)
    write(ROOT/'unmatched_workbook_traces.csv',unmatched)
    trace_counts=[]
    for trace in traces:
        values=np.asarray(workbook_arrays[trace['trace_id']])
        matched=sorted({row['source_filename'] for row in matches if row['trace_id']==trace['trace_id']})
        source_counts=[]
        for filename in matched:
            data=arrays[filename];masses=data['masses_kDa'];mask=data['selections']!=0
            source_counts.append((len(masses),int(mask.sum()),int((masses>0).sum()),int((mask&(masses>0)).sum()),int((~mask&(masses>0)).sum())))
        assert len(set(source_counts))<=1
        count=source_counts[0] if source_counts else (None,)*5
        trace_counts.append({'trace_id':trace['trace_id'],'workbook_label':trace['source_label'],
                             'construct_label':trace['construct_label'],'stratum':trace['stratum'],'condition':trace['condition'],
                             'matched_source_filenames':';'.join(matched),'source_mask_available':bool(matched),
                             'workbook_events':len(values),'workbook_positive_events':int((values>0).sum()),
                             'source_all_events':count[0],'source_selected_events':count[1],
                             'source_positive_events':count[2],'source_selected_positive_events':count[3],
                             'source_deselected_positive_events':count[4]})
    write(ROOT/'trace_source_event_counts.csv',trace_counts)
    used={row['source_filename'] for row in matches}
    unused=[row for row in inventory if row['source_filename'] not in used]
    write(ROOT/'unmatched_source_files.csv',unused)
    duplicates=[]
    names=list(arrays)
    for index,left in enumerate(names):
        a=arrays[left]['masses_kDa']
        for right in names[index+1:]:
            b=arrays[right]['masses_kDa']
            if len(a)==len(b) and np.allclose(a,b,rtol=0,atol=TOLERANCE_KDA):
                duplicates.append({'first':left,'second':right,'events':len(a),'exact_mass_equality':bool(np.array_equal(a,b)),
                                   'maximum_mass_difference_kda':float(np.max(np.abs(a-b))),
                                   'all_event_fields_identical':all(np.array_equal(arrays[left][key],arrays[right][key]) for key in arrays[left])})
    write(ROOT/'duplicate_source_mass_arrays.csv',duplicates)

    constructs=json.loads((ROOT.parent/'source_constructs.json').read_text())
    normalized=lambda s:''.join(c.lower() for c in s if c.isalnum())
    sequence_index={normalized(row['source_label']):row for row in constructs if not row['extant']}
    comparisons=[]
    for ancestor in ['1a','1b','1c','2','2a','2b','3a','3b','23']:
        first=f'MP_Anc{ancestor}.csv' if ancestor!='23' else 'MP_Anc2_3.csv'
        second=f'MP_Altall_Anc{ancestor}.csv'
        if first not in arrays or second not in arrays:continue
        ml=sequence_index.get('anc'+ancestor);alt=sequence_index.get('altallanc'+ancestor)
        valid=all(row is not None and not row['remainder'] and not row['internal_stop'] for row in [ml,alt])
        ambiguity=ancestor=='2b'
        for selection in ['all_finite_events','positive_events_only']:
            a=arrays[first]['masses_kDa'];b=arrays[second]['masses_kDa']
            a=a[np.isfinite(a)];b=b[np.isfinite(b)]
            if selection=='positive_events_only':a=a[a>0];b=b[b>0]
            comparisons.append({'ancestor':ancestor,'ml_file':first,'altall_file':second,'selection':selection,
                                'ml_events':len(a),'altall_events':len(b),'both_sequences_valid':valid,
                                'ml_export_software_version':software_versions[first],
                                'altall_export_software_version':software_versions[second],
                                'different_export_software_versions':software_versions[first]!=software_versions[second],
                                'workbook_source_label_conflict':ambiguity,
                                'sequence_identity_usable':valid and not ambiguity,
                                'ml_median_kda':float(np.median(a)),'altall_median_kda':float(np.median(b)),
                                'ml_p10_kda':float(np.quantile(a,.1)),'ml_p90_kda':float(np.quantile(a,.9)),
                                'altall_p10_kda':float(np.quantile(b,.1)),'altall_p90_kda':float(np.quantile(b,.9)),
                                'wasserstein_kda':float(wasserstein_distance(a,b)),
                                'empirical_CDF_maximum_distance':float(ks_2samp(a,b,method='asymp').statistic),
                                'normalized_monomer_wasserstein':float(wasserstein_distance(a/ml['tagged_mass_kda'],b/alt['tagged_mass_kda'])) if valid and not ambiguity else None,
                                'inference':'descriptive_single_export_per_construct; no independent biological replicate inference'})
    write(ROOT/'alternative_ancestor_distributions.csv',comparisons)
    peak_rows=[];headers=[]
    for filename in ['ActiveSides_Anc3a_plus_5.xlsx','Subunits_in_Oligomers_SEC_seperated_Dpimensis.xlsx']:
        source=next(entry['dataFile'] for entry in files if entry['dataFile']['filename']==filename)
        raw=(ROOT/'raw'/filename).read_bytes()
        assert len(raw)==source['filesize']
        assert hashlib.md5(raw).hexdigest()==source['checksum']['value'].lower().zfill(32)
        workbook=openpyxl.load_workbook(ROOT/'raw'/filename,read_only=True,data_only=True)
        sheet=workbook.worksheets[0]
        values=list(sheet.iter_rows(values_only=True))
        headers.append({'file':filename,'sheet':sheet.title,'rows':values})
        if filename.startswith('Active'):
            for column,state in [(1,2),(2,6)]:
                particle=values[4][column];subunits=values[5][column];fraction=values[6][column]
                assert subunits==state*particle
                peak_rows.append({'file':filename,'sample':'Anc3a+5','state_multiple':state,
                                  'source_count_header':values[3][column],'author_particle_count':particle,
                                  'author_subunit_count':subunits,'author_subunit_fraction':fraction,
                                  'header_conflict':False,'parameter_type':'author_aggregate_assignment; no peak position or width'})
        else:
            for row in values[4:10]:
                for column,state in enumerate([2,4,6,8,10,12,14]):
                    particle=row[3+column];subunits=row[11+column];fraction=row[22+column]
                    assert subunits==state*particle
                    peak_rows.append({'file':filename,'sample':row[2],'state_multiple':state,
                                      'source_count_header':values[3][3+column],'author_particle_count':particle,
                                      'author_subunit_count':subunits,'author_subunit_fraction':fraction,
                                      'header_conflict':column==0,'parameter_type':'author_aggregate_assignment; no peak position or width'})
        workbook.close()
    write(ROOT/'author_aggregate_state_counts.csv',peak_rows)
    (ROOT/'author_comparator_workbooks.json').write_text(json.dumps(headers,indent=2),encoding='utf-8')
    payload={'dataset_doi':'10.17617/3.S0HJ48','dataset_version':'1.0','dataset_license':'CC0-1.0',
             'metadata_sha256':hashlib.sha256((ROOT.parent/'edmond_metadata.json').read_bytes()).hexdigest(),
             'event_files':len(inventory),'bytes':sum(row['bytes'] for row in inventory),
             'exported_events_including_source_duplicates':sum(row['rows'] for row in inventory),
             'nonpositive_exported_mass_estimates':sum(row['nonpositive_mass'] for row in inventory),
             'nonfinite_mass_estimates':sum(row['nonfinite_mass'] for row in inventory),
             'schemas':dict(Counter(row['fields'] for row in inventory)),
             'source_export_software_versions':dict(Counter(software_versions.values())),
             'selection_patterns':dict(Counter(row['selection_value_counts'] for row in inventory)),
             'max_within_sign_calibration_residual_kda':max(row['maximum_residual_kda'] for row in calibrations),
             'source_deselected_events':sum(row['events'] for row in selections if row['selection']=='source_deselected'),
             'files_with_deselected_events':[row['source_filename'] for row in selections if row['selection']=='source_deselected' and row['events']>0],
             'uncalibrated_mass_files':[row['source_filename'] for row in inventory if row['nonfinite_mass']==row['rows']],
             'workbook_traces':len(traces),'matched_workbook_traces':len({row['trace_id'] for row in matches}),
             'match_type_counts':dict(Counter(row['match'] for row in matches)),
             'workbook_source_maximum_difference_kda':max(row['maximum_difference_kda'] for row in matches),
             'matching_tolerance_kda':TOLERANCE_KDA,'unmatched_workbook_labels':[row['source_label'] for row in unmatched],
             'unmatched_raw_filenames':[row['source_filename'] for row in unused],
             'duplicate_source_mass_arrays':duplicates,
             'alternative_ancestor_pairs':len({row['ancestor'] for row in comparisons}),
             'aggregate_author_assignment_rows':len(peak_rows),
             'peak_fit_parameter_tables_present_in_retrieved_files':False,
             'limits':'Exports contain calibrated event estimates, not movies or rejected-event histories. Selection flags do not establish upstream filtering. fit_errors is an event field, not a supplied population peak model. No biological replicate count inferred.'}
    (ROOT/'verification_results.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    all_receipts=[]
    for entry in files:
        source=entry['dataFile'];path=ROOT/'raw'/source['filename']
        if not path.is_file():continue
        receipt=json.loads((ROOT/'receipts'/f"{source['id']}.json").read_text(encoding='utf-8-sig'))
        raw=path.read_bytes()
        assert len(raw)==source['filesize']
        assert hashlib.md5(raw).hexdigest()==source['checksum']['value'].lower().zfill(32)
        assert hashlib.sha256(raw).hexdigest()==receipt['sha256']
        all_receipts.append(receipt)
    (ROOT/'all_download_manifest.json').write_text(json.dumps(all_receipts,indent=2),encoding='utf-8')
    print(json.dumps(payload,indent=2))


if __name__=='__main__':main()
