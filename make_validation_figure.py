from pathlib import Path
import hashlib
import json
import sys

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'dependencies'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT=BASE/'figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,
 'axes.titlesize':10,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':9,
 'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
BLUE='#23678d';ORANGE='#c8752d';GREY='#7f8790'
fits=pd.read_csv(BASE/'math/atlas_results/family_results.csv')
fits=fits[(fits.status=='executed')&(fits.tree=='treefile')&(fits.source_error==0)]
chosen=[fits[~fits.upper_boundary_supported.astype(bool)].sort_values('family').iloc[0].family,
        fits[fits.upper_plateau.astype(bool)].sort_values('family').iloc[0].family]
fig,axes=plt.subplots(2,2,figsize=(7.2,6.6),layout='constrained')
source_rows=[]
for col,family in enumerate(chosen):
    ax=axes[0,col]
    for error,color,style in [(0.,BLUE,'-'),(.15,ORANGE,'--')]:
        p=BASE/'math/atlas_results'/f'{family}_treefile_{error:.2f}.json'
        data=json.loads(p.read_text())
        profile=pd.DataFrame(data['profile'])
        delta=data['summary']['log_likelihood']-profile.log_likelihood
        ax.plot(profile.exit_rate,delta,style,color=color,label=f'Label error {error:g}')
        for x,y in zip(profile.exit_rate,delta):
            source_rows.append({'family':family,'source_error':error,'exit_rate':x,'delta_negative_log_likelihood':y})
    ax.axhline(1.92,color=GREY,lw=.8,ls=':')
    ax.set_xscale('log');ax.set_ylim(-.05,8)
    ax.set_xlabel('Exit rate per mean branch');ax.set_ylabel('Negative log likelihood above optimum')
    ax.set_title(f'{family}: '+('interior profile' if col==0 else 'upper plateau'),loc='left')
    ax.legend(frameon=False)
variance_path=BASE/'audit_existing/root_math/simulation_conditional_variance.csv'
if not variance_path.exists():variance_path=BASE/'validation/root_math/simulation_conditional_variance.csv'
d=pd.read_csv(variance_path)
ax=axes[1,0]
for subset,marker in [('all','o'),('variable_tips','^')]:
    s=d[d.subset==subset]
    ax.scatter(s.empirical_standardized_error,s.conditional_standardized_error,
               marker=marker,s=27,label=subset.replace('_',' '),facecolor=BLUE if subset=='all' else 'white',edgecolor=BLUE)
ax.axhline(0,color=GREY,lw=.7);ax.axvline(0,color=GREY,lw=.7)
ax.set_xlabel('Residual / empirical standard error');ax.set_ylabel('Residual / conditional standard error')
ax.set_title('Rare-event uncertainty diagnostic',loc='left');ax.legend(frameon=False)
ax=axes[1,1]
s=d[d.rate==.05].sort_values(['setting','subset']).reset_index(drop=True)
positions=np.arange(len(s))
ax.plot(positions,np.abs(s.empirical_standardized_error),'-o',color=ORANGE,label='Empirical variance',ms=4)
ax.plot(positions,np.abs(s.conditional_standardized_error),'--s',color=BLUE,label='Conditional variance',ms=3.5)
ax.axhline(4,color=GREY,lw=.8,ls=':')
ax.set_xticks(positions,[x.setting.replace('_','/')+(' V' if x.subset=='variable_tips' else ' A') for x in s.itertuples()],rotation=60,ha='right')
ax.set_ylabel('Absolute standardized residual');ax.set_title('Fixed low-rate cells',loc='left')
ax.legend(frameon=False)
for ax,letter in zip(axes.flat,'abcd'):
    ax.text(-.14,1.04,letter,transform=ax.transAxes,fontweight='bold',fontsize=11,va='bottom')
for ext in ['pdf','svg','png']:
    fig.savefig(OUT/f'Figure_S3_rate_profiles_and_rare_events.{ext}',dpi=600,bbox_inches='tight',pad_inches=.07)
pd.DataFrame(source_rows).to_csv(OUT/'Figure_S3_profile_curves.csv',index=False)
(OUT/'Figure_S3_provenance.json').write_text(json.dumps({'profile_group_selection':'First lexicographic group in each fixed profile category, at exact observations on the ML tree. No selection on evolutionary direction.',
 'groups':chosen,'variance_source_sha256':hashlib.sha256(variance_path.read_bytes()).hexdigest(),
 'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2))
print(json.dumps({'selected_groups':chosen,'variance_cases':len(d)}))
