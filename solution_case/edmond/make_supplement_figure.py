"""Supplementary source selection and published-model confidence figure."""

import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1]/'dependencies'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

BLUE='#23678d';ORANGE='#c8752d';GREEN='#228b79';GREY='#8b9299'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
 'axes.titlesize':10.5,'xtick.labelsize':10,'ytick.labelsize':10,'legend.fontsize':10,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
 'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})


def panel(ax,letter,title):
    ax.set_title(title,loc='left',pad=10)
    ax.text(-.13,1.045,letter,transform=ax.transAxes,fontsize=12,weight='bold',va='bottom')


def main():
    source=pd.read_csv(ROOT/'raw/MP_MAD59944.csv',comment='#')
    inventory=pd.read_csv(ROOT/'event_file_inventory.csv')
    authors=pd.read_csv(ROOT/'author_aggregate_state_counts.csv')
    confidence=pd.read_csv(ROOT/'prediction_confidence_by_region.csv')
    fig,axes=plt.subplots(3,2,figsize=(7.8,9.2),layout='constrained')
    fig.get_layout_engine().set(hspace=.12,wspace=.08)
    ax=axes[0,0];panel(ax,'a','Source selection and mass tails')
    for flag,label,color in [(1,'Selected',BLUE),(0,'Deselected',ORANGE)]:
        values=np.sort(source.loc[source.selections==flag,'masses_kDa'].dropna().to_numpy())
        ax.step(values,np.arange(1,len(values)+1)/len(values),where='post',color=color,lw=1.4,label=label)
    ax.axvline(0,color=GREY,lw=.7,ls=':');ax.set_xscale('symlog',linthresh=50)
    ax.set_xticks([-1000,0,1000],['−1000','0','1000'])
    ax.set_xlabel('Signed event mass (kDa; symmetric log scale)')
    ax.set_ylabel('Cumulative fraction')
    ax.set_ylim(0,1.03);ax.legend(frameon=False,loc='upper left',fontsize=10)
    ax.text(.98,.05,'MAD59944',transform=ax.transAxes,ha='right',color='#444444')
    ax=axes[0,1];panel(ax,'b','Signed event inventory')
    nonfinite=int(inventory.nonfinite_mass.sum());nonpositive=int(inventory.nonpositive_mass.sum())
    total=int(inventory.rows.sum());counts=[total-nonfinite-nonpositive,nonpositive,nonfinite]
    ax.bar(range(3),np.array(counts)/1000,color=[BLUE,ORANGE,GREY],width=.6)
    for i,count in enumerate(counts):ax.text(i,count/1000+6,f'{count:,}',ha='center',fontsize=10)
    ax.set_xticks(range(3),['Positive','Nonpositive','Nonfinite'])
    ax.set_ylabel('Exported event rows (thousands)');ax.set_ylim(0,345)
    ax=axes[1,0];panel(ax,'c','Particle and subunit fractions')
    anc=authors[authors['sample']=='Anc3a+5'].sort_values('state_multiple')
    particle=anc.author_particle_count.to_numpy();subunit=anc.author_subunit_count.to_numpy()
    matrix=np.stack([particle/particle.sum(),subunit/subunit.sum()])
    bottom=np.zeros(2)
    for column,label,color in [(0,'Dimer',BLUE),(1,'Hexamer',ORANGE)]:
        values=matrix[:,column]
        ax.bar([0,1],values,bottom=bottom,width=.55,color=color,label=label)
        for i,value in enumerate(values):ax.text(i,bottom[i]+value/2,f'{value:.1%}',ha='center',va='center',color='white',weight='bold',fontsize=10)
        bottom+=values
    ax.set_xticks([0,1],[f'Particles\n(n = {particle.sum():,})',f'Subunits\n(n = {subunit.sum():,})'])
    ax.set_ylabel('Fraction of author-assigned total');ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylim(0,1.12);ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,1.025),ncol=2)
    ax=axes[1,1];panel(ax,'d','SEC subunit fractions')
    sec=authors[authors['sample']!='Anc3a+5'].copy()
    samples=['F1','F2','F3','F4','F5','Dp'];states=[2,4,6,8,10,12,14]
    matrix=sec.pivot(index='sample',columns='state_multiple',values='author_subunit_fraction').loc[samples,states].to_numpy()
    im=ax.imshow(matrix,aspect='auto',vmin=0,vmax=1,cmap='Blues',interpolation='none')
    for i in range(len(samples)):
        for j in range(len(states)):
            value=matrix[i,j]
            ax.text(j,i,f'{100*value:.0f}' if value>0 else '·',ha='center',va='center',fontsize=10,color='white' if value>.55 else '#243441')
    ax.set_yticks(range(6),samples);ax.set_xticks(range(7),['2*','4','6','8','10','12','14'])
    ax.set_xlabel('Author-assigned subunits per particle');ax.set_ylabel('D. pimensis source fraction')
    bar=fig.colorbar(im,ax=ax,orientation='horizontal',shrink=.85,pad=.11,aspect=25)
    bar.set_label('Fraction of assigned subunits (cell labels: %)');bar.ax.xaxis.set_major_formatter(PercentFormatter(1))
    names=[('AlphafoldMultimer_prediction_Anc3b.pdb','Anc3b'),
           ('AlphafoldMultimerPrediction_C_fasciculata.pdb','C. fasciculata'),
           ('AlphafoldMultimerPrediction_M_xanthus.pdb','M. xanthus'),
           ('AlphafoldMultimerPrediction_N_inopinata.pdb','N. inopinata'),
           ('AlphafoldMultimerPrediction_P_americanus.pdb','P. americanus')]
    ax=axes[2,0];panel(ax,'e','Mean local confidence')
    for i,(filename,label) in enumerate(names):
        rows=confidence[confidence.source_filename==filename].set_index('region')
        a=rows.loc['contact_interface','mean_plddt'];b=rows.loc['noninterface','mean_plddt']
        ax.plot([a,b],[i,i],color='#b3b8bd',lw=1.3)
        ax.scatter(a,i,color=BLUE,s=31,label='Interface' if i==0 else None,zorder=3)
        ax.scatter(b,i,color=ORANGE,s=30,marker='s',label='Noninterface' if i==0 else None,zorder=3)
    ax.set_yticks(range(5),[label for _,label in names]);ax.invert_yaxis();ax.set_xlim(78,100)
    ax.set_xlabel('Mean per-residue pLDDT');ax.legend(frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.5,-.38),columnspacing=1)
    ax=axes[2,1];panel(ax,'f','Residues below pLDDT 70')
    for region,color,offset in [('contact_interface',BLUE,-.16),('noninterface',ORANGE,.16)]:
        values=[confidence[(confidence.source_filename==filename)&(confidence.region==region)].iloc[0].fraction_below_70 for filename,_ in names]
        ax.barh(np.arange(5)+offset,values,height=.28,color=color)
    ax.set_yticks(range(5),[label for _,label in names]);ax.invert_yaxis();ax.set_xlim(0,.20)
    ax.set_xticks([0,.05,.10,.15,.20])
    ax.set_xlabel('Fraction of residues with pLDDT < 70');ax.xaxis.set_major_formatter(PercentFormatter(1))
    stem=ROOT/'Figure_S2_source_selection_and_prediction_confidence'
    fig.savefig(stem.with_suffix('.pdf'),bbox_inches='tight',pad_inches=.09,metadata={'Creator':'','Producer':''})
    fig.savefig(stem.with_suffix('.svg'),bbox_inches='tight',pad_inches=.09,metadata={'Creator':'','Date':None})
    fig.savefig(stem.with_suffix('.png'),dpi=600,bbox_inches='tight',pad_inches=.09)
    fig.savefig(ROOT/'Figure_S2_preview.png',dpi=150,bbox_inches='tight',pad_inches=.09)
    plt.close(fig)
    files=['raw/MP_MAD59944.csv','event_file_inventory.csv','author_aggregate_state_counts.csv','prediction_confidence_by_region.csv']
    manifest={'source_files':[{'path':filename,'sha256':hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()} for filename in files],
              'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'raster_dpi':600,'vector_formats':['pdf','svg'],'new_predictions':False,
              'source_dois':['10.17617/3.S0HJ48','10.1038/s41467-024-54408-6']}
    (ROOT/'Figure_S2_source_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(json.dumps({'figure_stem':stem.name,'source_files':len(files),'raster_dpi':600}))


if __name__=='__main__':main()
