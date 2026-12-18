"""Validate cross-file consistency and plot the paired early comparisons."""
import csv
import math
import matplotlib as mpl
from matplotlib.font_manager import fontManager
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

def read(path):
    with open(path+'.csv') as f:
        return list(csv.DictReader(f))

def main():
    m={(r['case'],int(r['end']),r['method']):r for r in read('main')}
    for r in read('transfer'):
        if r['metric']=='delay_freq':continue
        joint=m[r['case'],int(r['end']),'JD']
        assert math.isclose(float(joint[r['metric']]),float(r['joint']),abs_tol=1e-12)
    for r in read('pairs'):
        a,b=[float(m[r['case'],int(r['end'+i]),r['method'+i]][r['metric']]) for i in '12']
        assert math.isclose(a-b,float(r['delta']),abs_tol=1e-12)
    for r in read('guard'):
        if r['case'] in ('null','loss','birth'):
            single=m[r['case'],int(r['end']),'I']
            if r['case']!='birth':
                assert float(r['accept'])<=float(single['declared'])
        assert float(r['ok_total'])<=float(r['accept'])
    for r in read('timing'):
        for key in ('500','857','1000'):
            assert float(r['ok_by'+key])<=min(float(r['by'+key]),float(r['ok']))
    rows=read('extensive')
    def vals(method,metric):
        return np.array([float(r['value']) for r in rows
                         if r['method']==method and r['metric']==metric])*100
    mpl.rcParams.update({'font.family':next((n for n in ['Noto Sans CJK SC','Microsoft YaHei','SimHei','Noto Sans CJK JP'] if n in {f.name for f in fontManager.ttflist}), 'sans-serif'),'font.size':11,'text.color':'#1b3445',
                         'axes.labelcolor':'#1b3445','xtick.color':'#1b3445','ytick.color':'#1b3445'})
    fig,axes=plt.subplots(1,2,figsize=(10,3.65))
    for ax,key,title,top in zip(axes,['ok','future'],['双径参数同时达标率（%）↑','后续未编码误码率（%）↓'],[80,12.5]):
        for i,(method,label,color) in enumerate([('full','仅 PUSCH 全网格软评分','#537390'),
                                              ('JD','PRACH 与首枚导频联合','#008675')]):
            bars=ax.bar(np.arange(3)+(i-.5)*.365,vals(method,key),.34,color=color,label=label)
            ax.bar_label(bars,fmt='%.2f',fontsize=9,padding=2)
        ax.set_title(title,fontsize=12)
        ax.set_ylim(0,top)
        ax.set_xticks(np.arange(3),['强反射共享','弱反射共享','反射方向变化'])
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#dce5eb')
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
    fig.tight_layout(rect=(0,.12,1,1))
    fig.savefig('early.png',dpi=200,bbox_inches='tight')
    print('All paired summary checks passed.')
if __name__=='__main__':main()
