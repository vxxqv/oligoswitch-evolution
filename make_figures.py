from pathlib import Path
import hashlib
import json
import sys

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'dependencies'))
sys.path.insert(0,str(BASE/'math'))
sys.path.insert(0,str(BASE/'cohort'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.collections import LineCollection
import networkx as nx
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from root_sensitivity import ReversibleTreeModel,equal_rates
from polymer_graphs import parse_polymer

OUT=BASE/'figures'
OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.labelsize':10.5,'axes.titlesize':10,
 'xtick.labelsize':10.5,'ytick.labelsize':10.5,'legend.fontsize':10.5,'axes.spines.top':False,
 'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
 'savefig.facecolor':'white','axes.linewidth':.6,'lines.linewidth':1.2})
BLUE='#23678d';ORANGE='#c8752d';GREEN='#228b79';RED='#b64455';GREY='#7f8790'
registry=[]
def table(path,sep=','):
    full=BASE/path
    registry.append({'path':str(path),'sha256':hashlib.sha256(full.read_bytes()).hexdigest()})
    return pd.read_csv(full,sep=sep)
def panel(ax,letter,title):
    ax.set_title(title,loc='left',pad=9)
    ax.annotate(letter,xy=(0,1),xycoords='axes fraction',xytext=(-23,7),textcoords='offset points',weight='bold',fontsize=11,va='bottom')
def save(fig,name):
    for extension in ['pdf','svg','png']:
        fig.savefig(OUT/f'{name}.{extension}',dpi=600,bbox_inches='tight',pad_inches=.07)
    plt.close(fig)
def ecdf(ax,values,label,color):
    values=np.sort(np.asarray(values,dtype=float));values=values[np.isfinite(values)]
    ax.step(values,np.arange(1,len(values)+1)/len(values),where='post',label=label,color=color)

manifest=table('cohort/assembly_manifest.tsv','\t')
graphs=table('graph_analysis/results/primary_graphs.csv')
sens=table('graph_analysis/results/definition_sensitivity.csv')
integrals=table('graph_analysis/results/filtration_integrals.csv')
nonmonomers=set(graphs.loc[graphs.subunits>1,'pdb_id'])
fig=plt.figure(figsize=(7.2,7.5),layout='constrained')
grid=fig.add_gridspec(3,2,width_ratios=[1.1,1])
ax=fig.add_subplot(grid[:,0])
families=sorted(manifest.family_id.unique())
states=[1,2,3,4,8,10]
matrix=np.full((len(families),5),np.nan)
for i,family in enumerate(families):
    subset=manifest[manifest.family_id==family].sort_values('pdb_id')
    for j,(_,row) in enumerate(subset.iterrows()):matrix[i,j]=states.index(int(row.subunits))
cmap=ListedColormap(['#e1e4e8','#a8d5e2','#67a9cf','#287ba5','#47a488','#cf7e36']);cmap.set_bad('white')
ax.imshow(matrix,aspect='auto',cmap=cmap,vmin=-.5,vmax=5.5)
for i in range(len(families)):
    for j in range(5):
        if np.isfinite(matrix[i,j]):ax.text(j,i,str(states[int(matrix[i,j])]),ha='center',va='center',fontsize=10.5,color='white' if matrix[i,j] in [3,4,5] else '#222222')
ax.set_yticks(range(len(families)),[x.split('.')[0] for x in families]);ax.set_xticks(range(5),range(1,6))
ax.set_xlabel('Eligible proteins within family');ax.set_ylabel('Homologous family')
panel(ax,'a','144 deposited assemblies')
ax=fig.add_subplot(grid[0,1]);panel(ax,'b','Connectivity across distance cutoffs')
for k,color in [(3,BLUE),(5,GREEN),(10,ORANGE),(20,RED)]:
    subset=integrals[(integrals.contact_order==k)&integrals.pdb_id.isin(nonmonomers)]
    ecdf(ax,subset.connectivity_threshold,f'{k} residue pairs',color)
ax.set_xlabel('Minimum connecting radius (Å)');ax.set_ylabel('Fraction of multimers');ax.legend(frameon=False,loc='lower right');ax.set_ylim(0,1.04)
ax=fig.add_subplot(grid[1,1]);panel(ax,'c','Preserved contact topology')
pivot=sens[sens.pdb_id.isin(nonmonomers)].pivot_table(index='contact_order',columns='radius',values='isomorphic_to_primary',aggfunc='mean')
im=ax.imshow(100*pivot,aspect='auto',vmin=0,vmax=100,cmap='YlGnBu')
ax.set_xticks(range(len(pivot.columns)),[f'{x:g}' for x in pivot.columns]);ax.set_yticks(range(4),pivot.index)
ax.set_xlabel('Heavy-atom distance cutoff (Å)');ax.set_ylabel('Minimum residue pairs')
for i in range(pivot.shape[0]):
    for j in range(pivot.shape[1]):ax.text(j,i,f'{100*pivot.iloc[i,j]:.0f}',ha='center',va='center',fontsize=10.5,color='white' if pivot.iloc[i,j]>.65 else '#111111')
fig.colorbar(im,ax=ax,shrink=.75,label='Percentage of 95 multimers')
ax=fig.add_subplot(grid[2,1]);panel(ax,'d','Geometric stability margin')
ecdf(ax,graphs[graphs.subunits>1].sufficient_atom_displacement_bound,'95 multimers',BLUE)
ax.axvline(.25,color=GREY,linestyle=':',lw=.8)
ax.set_xlabel('Per-atom stability threshold (Å)');ax.set_ylabel('Cumulative fraction');ax.set_ylim(0,1.04)
save(fig,'Figure_1_contact_robustness')

alternates=table('cohort/assembly_discordance_manifest.tsv','\t')
altgraphs=table('graph_analysis/discordance_results/primary_graphs.csv')
fig=plt.figure(figsize=(7.2,6.8),layout='constrained');grid=fig.add_gridspec(2,3,height_ratios=[1.2,1])
ax=fig.add_subplot(grid[0,:2]);panel(ax,'a','Alternative deposited assemblies')
entries=sorted(alternates.pdb_id.unique())
for y,entry in enumerate(entries):
    values=alternates[alternates.pdb_id==entry].subunits.astype(int)
    ax.plot([values.min(),values.max()],[y,y],color=GREY,lw=1.3)
    ax.scatter(values,[y]*len(values),c=BLUE,s=25,zorder=3)
ax.set_yticks(range(len(entries)),entries);ax.invert_yaxis();ax.set_xlabel('Subunits in deposited assembly');ax.set_xlim(0,max(alternates.subunits)+1)
ax=fig.add_subplot(grid[0,2]);panel(ax,'b','Annotation agreement')
matched=manifest.source_atlas_state_matches_current_assignment.astype(str).str.lower().eq('true')
ax.bar(['Same\ncount','Different\ncount'],[matched.sum(),(~matched).sum()],color=[BLUE,ORANGE],width=.6)
for i,value in enumerate([matched.sum(),(~matched).sum()]):ax.text(i,value+2,str(value),ha='center')
ax.set_ylabel('Proteins');ax.set_ylim(0,155)
entry=entries[0]
choices=alternates[alternates.pdb_id==entry].sort_values('subunits').drop_duplicates('subunits')
selected=list(choices.iloc[[0,-1]].itertuples())
for col,row in enumerate(selected):
    ax=fig.add_subplot(grid[1,col]);panel(ax,chr(ord('c')+col),f'{entry}, assembly {row.assembly_id}')
    path=BASE/'cohort/raw/assemblies'/f'{entry}-assembly{row.assembly_id}.cif.gz'
    chains,_,_=parse_polymer(path)
    ca={c:np.array([a['xyz'] for a in atoms if a['atom']=='CA']) for c,atoms in chains.items()}
    whole=np.concatenate(list(ca.values()));center=whole.mean(axis=0)
    _,_,vt=np.linalg.svd(whole-center,full_matrices=False)
    colors=plt.get_cmap('tab10')
    for i,(chain,coords) in enumerate(sorted(ca.items())):
        projected=(coords-center)@vt.T
        ax.plot(projected[:,0],projected[:,1],color=colors(i),lw=.6,alpha=.9)
    ax.set_aspect('equal');ax.set_xlabel('Principal axis 1 (Å)');ax.set_ylabel('Principal axis 2 (Å)')
    ax.text(.02,.98,f'{len(chains)} chains',transform=ax.transAxes,va='top',fontsize=10.5)
ax=fig.add_subplot(grid[1,2]);panel(ax,'e','Alternative graph architectures')
bubbles=altgraphs.groupby(['subunits','cycle_rank']).agg(count=('pdb_id','size'),stability=('settings_isomorphic_fraction','mean')).reset_index()
im=ax.scatter(bubbles.subunits,bubbles.cycle_rank,c=bubbles.stability,cmap='YlGnBu',vmin=0,vmax=1,s=bubbles['count']*14+100,edgecolors='#444444',linewidths=.3)
for row in bubbles.itertuples():ax.text(row.subunits,row.cycle_rank,str(row.count),ha='center',va='center',fontsize=10.5,color='white' if row.stability>.65 else 'black')
fig.colorbar(im,ax=ax,shrink=.6,label='Preserved definitions')
ax.set_xlabel('Subunits');ax.set_ylabel('Independent graph cycles')
ax.margins(x=.28,y=.20)
save(fig,'Figure_2_assembly_alternatives')

atlas=table('math/atlas_results/family_results.csv')
atlas=atlas[atlas.status=='executed'].copy();atlas['coarse_family']=atlas.family.str.split('.').str[0]
primary=atlas[(atlas.tree=='treefile')&(atlas.source_error==0)].copy()
denom=np.maximum(primary.total_jumps,1e-12)
primary['low']=primary.minimum_continuous_gain_minus_loss/denom
primary['high']=primary.maximum_continuous_gain_minus_loss/denom
primary['reference']=(primary.mad_root_gains-primary.mad_root_losses)/denom
ordered=primary.sort_values(['reference','family'])
fig=plt.figure(figsize=(7.2,6.6),layout='constrained');grid=fig.add_gridspec(2,2,width_ratios=[1.1,1])
ax=fig.add_subplot(grid[:,0]);panel(ax,'a','Directional counts over all roots')
for y,row in enumerate(ordered.itertuples()):
    color=GREY if row.continuous_direction_reversal else BLUE
    ax.plot([row.low,row.high],[y,y],color=color,alpha=.6,lw=.65)
ax.scatter(ordered.reference,np.arange(len(ordered)),color=ORANGE,s=3,zorder=3,label='First archived MAD root')
ax.axvline(0,color='black',lw=.6);ax.set_xlim(-1.03,1.03);ax.set_ylim(-2,len(ordered)+1)
ax.set_xlabel('(Expected gains − losses) / total jumps');ax.set_ylabel('Phylogenetic groups, ordered by reference imbalance');ax.legend(frameon=False,loc='upper left',fontsize=10.5)
ax=fig.add_subplot(grid[0,1]);panel(ax,'b','Root-sensitive sign by observation model')
positions=np.arange(4)
for offset,(tree,label,color) in zip([-.16,.16],[('treefile','ML tree',BLUE),('contree','Consensus',GREEN)]):
    values=[atlas[(atlas.tree==tree)&(atlas.source_error==error)].continuous_direction_reversal.mean() for error in [0,.05,.15,.30]]
    ax.bar(positions+offset,values,width=.3,label=label,color=color)
ax.set_xticks(positions,['0','0.05','0.15','0.30']);ax.set_xlabel('Declared symmetric label-error probability');ax.set_ylabel('Fraction changing imbalance sign');ax.set_ylim(0,1);ax.legend(frameon=False)
ax=fig.add_subplot(grid[1,1]);panel(ax,'c','Continuous root search')
tree=nx.Graph();tree.add_edge(0,1,length=2)
q,pi=equal_rates(2);model=ReversibleTreeModel(tree,{0:[.9,.1],1:[.6,.4]},q,pi)
fractions=np.linspace(0,1,401);values=np.array([model.counts_at_edge_root(0,1,x)[0] for x in fractions])
ax.plot(fractions,values,color=BLUE)
quartiles=np.linspace(0,1,5);ax.scatter(quartiles,[model.counts_at_edge_root(0,1,x)[0] for x in quartiles],color=ORANGE,s=20,label='Quarter-edge grid')
stationary=model.stationary_root_fractions(0,1)[0]
ax.scatter([stationary],[model.counts_at_edge_root(0,1,stationary)[0]],marker='*',s=65,color=RED,label='Analytic stationary point',zorder=4)
ax.set_xlabel('Root position along branch / branch length');ax.set_ylabel('Conditional expected gains');ax.legend(frameon=False,fontsize=10.5)
pd.DataFrame({'fraction':fractions,'expected_gains':values}).to_csv(OUT/'Figure_3_analytic_curve.csv',index=False)
save(fig,'Figure_3_root_uncertainty')

conditional_path=BASE/'math/ascertainment_results/ascertainment_results.csv'
conditional=table('math/ascertainment_results/ascertainment_results.csv') if conditional_path.exists() else pd.DataFrame()
sim=table('validation/root_math/simulation_ascertainment.csv')
cal=table('validation/root_math/simulation_calibration.csv')
moments=table('validation/root_math/simulation_count_moments.csv')
fig,axes=plt.subplots(3,2,figsize=(7.2,8.3),layout='constrained')
ax=axes[0,0];panel(ax,'a','Hidden state changes')
endpoint=primary.endpoint_gains+primary.endpoint_losses
ax.scatter(endpoint,primary.total_jumps,c=np.where(primary.upper_boundary_supported,ORANGE,BLUE),s=9,alpha=.65,edgecolors='none')
ax.plot([.01,1e6],[.01,1e6],color=GREY,ls=':',lw=.8);ax.set_xscale('log');ax.set_yscale('log')
ax.set_xlim(max(.01,endpoint.min()*.7),endpoint.max()*1.5);ax.set_ylim(max(.01,primary.total_jumps.min()*.7),primary.total_jumps.max()*2)
ax.set_xlabel('Expected differing endpoints');ax.set_ylabel('Expected CTMC jumps')
ax=axes[0,1];panel(ax,'b','Sensitivity to label error')
paired=primary.merge(atlas[(atlas.tree=='treefile')&(atlas.source_error==.15)],on='family',suffixes=('_zero','_error'))
ax.scatter(paired.exit_rate_per_mean_edge_zero,paired.exit_rate_per_mean_edge_error,s=8,color=BLUE,alpha=.55)
ax.plot([1e-4,1e3],[1e-4,1e3],color=GREY,ls=':');ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Fitted rate, error = 0');ax.set_ylabel('Fitted rate, error = 0.15')
ax=axes[1,0];panel(ax,'c','Conditioning on tip variation')
if not conditional.empty:
    joined=primary.merge(conditional[conditional.source_error==0],on='family')
    ax.scatter(joined.exit_rate_per_mean_edge,joined.conditional_exit_rate,s=8,color=GREEN,alpha=.6)
    ax.plot([1e-4,1e3],[1e-4,1e3],color=GREY,ls=':');ax.set_xscale('log');ax.set_yscale('log')
ax.set_xlabel('Unconditioned fitted rate');ax.set_ylabel('Conditioned fitted rate')
ax=axes[1,1];panel(ax,'d','Simulation calibration')
grouped=moments.groupby(['setting','rate'])[['expected_total','realized_total']].mean()
ax.scatter(grouped.realized_total,grouped.expected_total,s=26,color=BLUE)
maximum=max(grouped.realized_total.max(),grouped.expected_total.max())*1.1
ax.plot([0,maximum],[0,maximum],color=GREY,ls=':');ax.set_xlabel('Mean realized jumps');ax.set_ylabel('Mean conditional expectation')
ax=axes[2,0];panel(ax,'e','Ascertainment bias')
for method,label,color,marker in [('all','All characters',BLUE,'o'),('variable_naive','Variable, naive',ORANGE,'s'),('variable_conditioned','Variable, conditioned',GREEN,'^')]:
    d=sim[sim.method==method]
    ax.plot(d.true_rate,d.rate_estimate,marker=marker,color=color,label=label)
ax.plot([.05,3],[.05,3],ls=':',color=GREY);ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Simulated exit rate');ax.set_ylabel('Pooled fitted exit rate');ax.legend(frameon=False,fontsize=10.5)
ax=axes[2,1];panel(ax,'f','Rate-profile support')
for flag,label,color in [(False,'Interior profile',BLUE),(True,'Upper bound supported',ORANGE)]:
    d=primary[primary.upper_boundary_supported==flag]
    ecdf(ax,d.exit_rate_per_mean_edge,label,color)
ax.set_xscale('log');ax.set_xlabel('Fitted exit rate');ax.set_ylabel('Cumulative fraction');ax.legend(frameon=False,fontsize=10.5,loc='lower right')
save(fig,'Figure_4_rates_and_validation')

proteins=table('cohort/conservation/protein_contrasts.tsv','\t')
families_table=table('cohort/conservation/family_contrasts.tsv','\t')
summary=table('cohort/conservation/summary.tsv','\t')
protein_primary=proteins[(proteins.variant=='primary')&(proteins.status=='included_contrast')]
family_primary=families_table[families_table.variant=='primary'].sort_values('mean_entropy_difference_bits')
fig=plt.figure(figsize=(7.2,6.6),layout='constrained');grid=fig.add_gridspec(2,2)
ax=fig.add_subplot(grid[:,0]);panel(ax,'a','Conservation after matched comparison')
for y,row in enumerate(family_primary.itertuples()):
    values=protein_primary[protein_primary.family_id==row.family_id].mean_entropy_difference_bits
    ax.plot([values.min(),values.max()],[y,y],color=GREY,lw=.8)
    ax.scatter(values,[y]*len(values),s=15,facecolors='white',edgecolors=GREY,linewidths=.7)
    ax.scatter([row.mean_entropy_difference_bits],[y],s=28,color=BLUE,zorder=4)
row=summary[summary.variant=='primary'].iloc[0];y=len(family_primary)+1
ax.errorbar(row.equal_family_entropy_difference_bits,y,xerr=[[row.equal_family_entropy_difference_bits-row.bootstrap_95ci_lower_bits],[row.bootstrap_95ci_upper_bits-row.equal_family_entropy_difference_bits]],fmt='D',color=RED,capsize=3)
ax.set_yticks(list(range(len(family_primary)))+[y],list(family_primary.family_id.str.split('.').str[0])+['Family-weighted mean'])
ax.axvline(0,color='black',lw=.7);ax.invert_yaxis();ax.set_xlabel('Interface minus matched-control entropy (bits)')
ax=fig.add_subplot(grid[0,1]);panel(ax,'b','Protein-level contrasts')
ax.scatter(protein_primary.mean_matched_control_entropy_bits,protein_primary.mean_interface_entropy_bits,s=18,color=BLUE,alpha=.7)
ax.plot([0,4],[0,4],ls=':',color=GREY);ax.set_xlabel('Matched noninterface entropy (bits)');ax.set_ylabel('Interface entropy (bits)');ax.set_xlim(0,3.5);ax.set_ylim(0,3.5)
ax=fig.add_subplot(grid[1,1]);panel(ax,'c','Fixed analysis sensitivities')
labels=['Primary','Occupancy ≥ 0.9','Sequence-concordant','Both restrictions']
for i,row in enumerate(summary.itertuples()):
    ax.errorbar(row.equal_family_entropy_difference_bits,i,xerr=[[row.equal_family_entropy_difference_bits-row.bootstrap_95ci_lower_bits],[row.bootstrap_95ci_upper_bits-row.equal_family_entropy_difference_bits]],fmt='o',color=BLUE,capsize=3)
ax.set_yticks(range(4),labels);ax.axvline(0,color='black',lw=.7);ax.invert_yaxis();ax.set_xlabel('Equal-family difference, 95% bootstrap interval')
save(fig,'Figure_5_matched_conservation')

inventory=table('solution_case/results/trace_inventory.csv')
assignments=table('solution_case/edmond/primary_selection_assignment_sensitivity.csv')
motifs=table('solution_case/results/prosite_ps00480.csv')
agreement=table('solution_case/results/alignment_pair_agreement.csv')
profiles=table('solution_case/results/alignment_profiles.csv')
primary_traces=inventory[(inventory.stratum=='extant')&(inventory.condition=='baseline')&inventory.sequence_valid].sort_values('trace_id').drop_duplicates('construct_label')
primary_traces=primary_traces.sort_values('construct_label')
bins=np.linspace(0,24,481);centers=(bins[:-1]+bins[1:])/2
density_table=table('solution_case/edmond/primary_density_source_selected_positive.csv')
density_table=density_table.set_index(density_table.columns[0])
density=density_table.loc[primary_traces.trace_id].to_numpy()
assert density.shape==(35,480)
fig=plt.figure(figsize=(7.2,7.6),layout='constrained');grid=fig.add_gridspec(3,2,width_ratios=[1.2,1])
ax=fig.add_subplot(grid[:,0]);panel(ax,'a','Measured mass profiles')
im=ax.imshow(density,aspect='auto',extent=[0,24,len(density)-.5,-.5],cmap='magma_r',vmin=0,vmax=1)
labels=[(x.split()[0] if x.split()[1] in ['sp.','bacterium'] else x.split()[0][0]+'.')+' '+x.split()[1] for x in primary_traces.construct_label]
ax.set_yticks(range(len(labels)),labels,fontsize=10.5);ax.set_xlabel('Mass / tagged monomer mass');ax.set_xticks([0,2,4,6,8,12,18,24])
fig.colorbar(im,ax=ax,orientation='horizontal',pad=.08,shrink=.75,label='Within-trace scaled density')
for x in [2,4,6,8,18]:ax.axvline(x,color='#999999',lw=.3,alpha=.4)
ax=fig.add_subplot(grid[0,1]);panel(ax,'b','Mass-window ambiguity')
sub=assignments[assignments.trace_id.isin(primary_traces.trace_id)&(assignments.view=='source_selected_positive')]
for tolerance,color in [(.1,BLUE),(.15,ORANGE),(.2,GREEN)]:
    d=sub[np.isclose(sub.relative_tolerance,tolerance)]
    ecdf(ax,d.ambiguous_count/d.positive_events,f'{tolerance:.0%}',color)
ax.set_xlabel('Fraction in overlapping windows');ax.set_ylabel('Cumulative fraction');ax.legend(frameon=False,fontsize=10.5,loc='lower right')
ax=fig.add_subplot(grid[1,1]);panel(ax,'c','Alignment agreement')
ax.hist(agreement.pair_alignment_jaccard,bins=np.linspace(.85,1,16),color=BLUE,edgecolor='white',linewidth=.4)
ax.set_xlabel('Residue-pair Jaccard');ax.set_ylabel('Sequence pairs')
ax=fig.add_subplot(grid[2,1]);panel(ax,'d','Citrate-synthase signature')
positive=int((motifs.motif_count>0).sum());negative=len(motifs)-positive
ax.bar(['PS00480\nmatch','No exact\nmatch'],[positive,negative],color=[BLUE,GREY],width=.6)
for i,value in enumerate([positive,negative]):ax.text(i,value+.5,str(value),ha='center')
ax.set_ylabel('Extant protein sequences');ax.set_ylim(0,36)
pd.DataFrame(density,index=primary_traces.trace_id,columns=centers).to_csv(OUT/'Figure_6_mass_density_matrix.csv')
save(fig,'Figure_6_sequence_and_solution_evidence')

fig,axes=plt.subplots(2,2,figsize=(7.2,5.5),layout='constrained')
ax=axes[0,0];panel(ax,'a','Coverage of the structural cohort')
ax.scatter(graphs.minimum_observed_coverage,graphs.settings_isomorphic_fraction,c=BLUE,s=18,alpha=.7)
ax.set_xlabel('Minimum observed chain coverage');ax.set_ylabel('Contact definitions preserving topology')
ax=axes[0,1];panel(ax,'b','Matching coverage')
ecdf(ax,protein_primary.matching_coverage_eligible,'59 proteins',BLUE);ax.set_xlabel('Matched fraction of eligible interface residues');ax.set_ylabel('Cumulative fraction')
ax=axes[1,0];panel(ax,'c','Alignment occupancy')
for method,color in [('MAFFT',BLUE),('ClustalOmega',ORANGE)]:
    d=profiles[profiles.method==method];ax.plot(d.column/d.column.max(),d.weighted_occupancy,label=method,color=color,alpha=.8,lw=.7)
ax.set_xlabel('Relative alignment position');ax.set_ylabel('Sequence-weighted occupancy');ax.legend(frameon=False)
ax=axes[1,1];panel(ax,'d','Isolated-chain surface calculation')
sasa=table('cohort/sasa/isolated_chain_sasa_summary.tsv','\t')
ax.scatter(sasa.residue_count,sasa.total_sasa_A2_200,s=15,color=BLUE)
ax.set_xlabel('Observed residues');ax.set_ylabel('Solvent-accessible area (Å²)')
save(fig,'Figure_S1_coverage_and_alignment')
(OUT/'figure_source_manifest.json').write_text(json.dumps({'source_tables':list({r['path']:r for r in registry}.values()),'figure_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'raster_dpi':600,'vector_formats':['pdf','svg']},indent=2))
print(json.dumps({'figures':sorted(p.name for p in OUT.glob('*.pdf'))}))
