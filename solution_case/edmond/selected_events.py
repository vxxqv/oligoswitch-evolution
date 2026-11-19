"""Fixed-cohort selection sensitivity for source mass-photometry events."""

import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1]/'dependencies'))
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

TOLERANCES=(.10,.15,.20)
BINS=np.linspace(0,24,481)


def assignment(normalized,tolerance):
    lower=np.maximum(1,np.ceil(normalized/(1+tolerance)).astype(np.int64))
    upper=np.floor(normalized/(1-tolerance)).astype(np.int64)
    multiplicity=np.maximum(0,upper-lower+1)
    explicit=np.zeros(len(normalized),dtype=np.int64)
    for state in range(1,int(upper.max(initial=0))+1):
        explicit+=(np.abs(normalized-state)<=tolerance*state)
    assert np.array_equal(multiplicity,explicit)
    return multiplicity,lower


def main():
    inventory=pd.read_csv(ROOT.parent/'results/trace_inventory.csv')
    particles=pd.read_csv(ROOT.parent/'results/particles.csv.gz')
    matches=pd.read_csv(ROOT/'workbook_source_matches.csv')
    primary=inventory[(inventory.stratum=='extant')&(inventory.condition=='baseline')&inventory.sequence_valid]
    primary=primary.sort_values('trace_id').drop_duplicates('construct_label').sort_values('construct_label')
    assert len(primary)==35
    cohort=[];summaries=[];bands=[];density={view:[] for view in ['workbook_positive','source_selected_positive']}
    event_path=ROOT/'primary_normalized_events.csv.gz'
    with gzip.open(event_path,'wt',encoding='utf-8',newline='') as handle:
        fields=['trace_id','view','source_filename','source_mask_available','original_row_1based','mass_kda','tagged_monomer_kda','normalized_mass']
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader()
        for row in primary.itertuples():
            frame=particles[particles.trace_id==row.trace_id]
            workbook=frame.mass_kda.to_numpy()
            wb_mask=np.isfinite(workbook)&(workbook>0)
            wb=workbook[wb_mask];wb_indices=np.flatnonzero(wb_mask)+1
            filenames=sorted(matches.loc[matches.trace_id==row.trace_id,'source_filename'].unique())
            source_mask_available=bool(filenames)
            if filenames:
                source_name=filenames[0]
                source=pd.read_csv(ROOT/'raw'/source_name,comment='#')
                assert set(source.selections.unique())<={0,1}
                assert np.allclose(source.masses_kDa,workbook,rtol=0,atol=1e-9)
                mask=(source.selections.to_numpy()==1)&np.isfinite(source.masses_kDa.to_numpy())&(source.masses_kDa.to_numpy()>0)
                selected=source.loc[mask,'masses_kDa'].to_numpy();selected_indices=np.flatnonzero(mask)+1
                provenance='raw_source_selections_equal_1_and_positive_mass'
            else:
                source_name='';selected=wb;selected_indices=wb_indices
                provenance='workbook_positive_fallback_source_mask_unavailable'
            cohort.append({'trace_id':row.trace_id,'construct_label':row.construct_label,'workbook_label':row.source_label,
                           'source_filename_used':source_name,'equivalent_source_filenames':';'.join(filenames),
                           'source_mask_available':source_mask_available,'selection_provenance':provenance,
                           'tagged_monomer_kda':row.tagged_monomer_kda,'workbook_all_events':len(workbook),
                           'workbook_nonpositive_events':int((workbook<=0).sum()),
                           'workbook_positive_events':len(wb),'selected_positive_events':len(selected),
                           'deselected_positive_events':len(wb)-len(selected),
                           'selected_positive_mass_median_kda':float(np.median(selected)),
                           'selected_positive_above_display_range_24':int((selected/row.tagged_monomer_kda>24).sum())})
            for view,values,indices in [('workbook_positive',wb,wb_indices),('source_selected_positive',selected,selected_indices)]:
                normalized=values/row.tagged_monomer_kda
                for mass,norm,index in zip(values,normalized,indices):
                    writer.writerow({'trace_id':row.trace_id,'view':view,'source_filename':source_name if view=='source_selected_positive' else '',
                                     'source_mask_available':source_mask_available,'original_row_1based':int(index),
                                     'mass_kda':float(mass),'tagged_monomer_kda':row.tagged_monomer_kda,'normalized_mass':float(norm)})
                histogram=np.histogram(normalized,bins=BINS)[0].astype(float)
                smoothed=gaussian_filter1d(histogram,2.4)
                density[view].append(smoothed/smoothed.max() if smoothed.max() else smoothed)
                for tolerance in TOLERANCES:
                    multiplicity,lower=assignment(normalized,tolerance)
                    counts={name:int(mask.sum()) for name,mask in [('unassigned',multiplicity==0),('unique',multiplicity==1),('ambiguous',multiplicity>1)]}
                    summaries.append({'trace_id':row.trace_id,'construct_label':row.construct_label,'view':view,
                                      'source_mask_available':source_mask_available,'selection_provenance':provenance if view=='source_selected_positive' else 'workbook_positive',
                                      'relative_tolerance':tolerance,'positive_events':len(values),
                                      **{key+'_count':value for key,value in counts.items()},
                                      **{key+'_fraction':value/len(values) for key,value in counts.items()},
                                      'maximum_candidate_integer':int(np.floor(normalized.max()/(1-tolerance))),
                                      'explicit_integer_enumeration_verified':True})
                    for state in np.unique(lower[multiplicity==1]):
                        count=int(((multiplicity==1)&(lower==state)).sum())
                        bands.append({'trace_id':row.trace_id,'view':view,'relative_tolerance':tolerance,
                                      'mass_multiple':int(state),'unique_events':count,'fraction_positive_events':count/len(values)})
    pd.DataFrame(cohort).to_csv(ROOT/'primary_selected_cohort.csv',index=False)
    summary=pd.DataFrame(summaries)
    summary.to_csv(ROOT/'primary_selection_assignment_sensitivity.csv',index=False)
    pd.DataFrame(bands).to_csv(ROOT/'primary_selection_unique_bands.csv',index=False)
    centers=(BINS[:-1]+BINS[1:])/2
    for view,matrix in density.items():
        pd.DataFrame(matrix,index=pd.Index(primary.trace_id,name='trace_id'),columns=centers).to_csv(ROOT/f'primary_density_{view}.csv')
    comparisons=[]
    for tolerance in TOLERANCES:
        before=summary[(summary.view=='workbook_positive')&(summary.relative_tolerance==tolerance)].set_index('trace_id')
        after=summary[(summary.view=='source_selected_positive')&(summary.relative_tolerance==tolerance)].set_index('trace_id')
        assert set(before.index)==set(after.index)==set(primary.trace_id)
        for trace in primary.trace_id:
            a=before.loc[trace];b=after.loc[trace]
            comparisons.append({'trace_id':trace,'construct_label':a.construct_label,'relative_tolerance':tolerance,
                                'source_mask_available':bool(b.source_mask_available),
                                'workbook_positive_events':int(a.positive_events),'selected_positive_events':int(b.positive_events),
                                **{f'workbook_{name}_fraction':float(a[name+'_fraction']) for name in ['unique','ambiguous','unassigned']},
                                **{f'selected_{name}_fraction':float(b[name+'_fraction']) for name in ['unique','ambiguous','unassigned']},
                                **{f'difference_{name}_fraction':float(b[name+'_fraction']-a[name+'_fraction']) for name in ['unique','ambiguous','unassigned']}})
    compare=pd.DataFrame(comparisons)
    compare.to_csv(ROOT/'primary_selection_comparison.csv',index=False)
    aggregate=[]
    for (view,tolerance),subset in summary.groupby(['view','relative_tolerance'],sort=True):
        aggregate.append({'view':view,'relative_tolerance':float(tolerance),'traces':len(subset),
                          'positive_events':int(subset.positive_events.sum()),
                          **{f'median_trace_{name}_fraction':float(subset[name+'_fraction'].median()) for name in ['unique','ambiguous','unassigned']},
                          **{f'pooled_event_{name}_fraction':float(subset[name+'_count'].sum()/subset.positive_events.sum()) for name in ['unique','ambiguous','unassigned']}})
    pd.DataFrame(aggregate).to_csv(ROOT/'primary_selection_aggregate.csv',index=False)
    payload={'primary_traces':len(primary),'source_mask_available_traces':sum(row['source_mask_available'] for row in cohort),
             'fallback_traces':[row['workbook_label'] for row in cohort if not row['source_mask_available']],
             'workbook_positive_events':sum(row['workbook_positive_events'] for row in cohort),
             'selected_positive_events':sum(row['selected_positive_events'] for row in cohort),
             'removed_source_deselected_positive_events':sum(row['deselected_positive_events'] for row in cohort),
             'changed_traces':[row['workbook_label'] for row in cohort if row['deselected_positive_events']],
             'tolerances':list(TOLERANCES),'integer_search':'all positive integers; no upper state cap',
             'density_display':{'range':[0,24],'bins':480,'Gaussian_sigma_bins':2.4,'scaling':'within-trace maximum after smoothing'},
             'assignment_denominator':'finite positive events in the declared view; same 35 traces in every comparison',
             'identity':'the lexicographically first matched CSV is used when source duplicates have identical arrays',
             'limitations':'integer-window overlap is measurement-description ambiguity, not evidence of biological mixtures or inferred oligomer states',
             'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             'input_sha256':{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in
                             ['../results/trace_inventory.csv','../results/particles.csv.gz','workbook_source_matches.csv','all_download_manifest.json']}}
    (ROOT/'primary_selection_results.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(json.dumps(payload,indent=2))


if __name__=='__main__':main()
