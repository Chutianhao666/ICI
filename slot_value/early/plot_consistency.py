"""Check the exported rates and plot independently tested common thresholds."""
import csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager


def read(name):
    with Path(name).open() as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        assert np.isclose(int(r['accepted']) / int(r['n']), float(r['accept']))
    return rows


def main():
    data = read('normalized.csv')
    assert len(read('consistency.csv')) == 228
    assert len(read('confirmation.csv')) == 28
    assert len(data) == 54
    fonts = {f.name for f in fontManager.ttflist}
    chosen = next((f for f in ('Noto Sans CJK SC','Microsoft YaHei','SimHei',
                               'Noto Sans CJK JP') if f in fonts), 'sans-serif')
    mpl.rcParams.update({'font.family':chosen,'font.size':11,'axes.unicode_minus':False})
    fig, axes = plt.subplots(1,2,figsize=(10,4.05),sharey=True)
    for ax,case,title in zip(axes,['base','weak'],['强反射   100 ns，−3.14 dB',
                                                      '弱反射   282.8 ns，−10.9 dB']):
        for m,name,color,marker in [('loss5','原软判据','#748499','s'),
                                    ('direction5','频差方向检验','#d17e23','^'),
                                    ('normalized5','按估计反射强度归一化','#00796e','o')]:
            subset = [r for r in data if r['case']==case and r['method']==m]
            assert len({r['threshold'] for r in data if r['method']==m})==1
            jump=[0 if r['jump_hz']=='random' else int(r['jump_hz']) for r in subset]
            assert jump==[0,200,400,600,900]
            rates=np.array([100*float(r['accept']) for r in subset])
            ax.plot(jump,rates,marker=marker,label=name,color=color,linewidth=2)
        ax.set_xticks(jump)
        ax.set_ylim(-3,104)
        ax.set_title(title,fontsize=12)
        ax.set_xlabel('两段差分多普勒之差的绝对值（Hz）')
        ax.grid(axis='y',color='#dce5eb')
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    axes[0].set_ylabel('允许共享的比例（%）')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
    fig.tight_layout(rect=(0,.10,1,1))
    fig.savefig('consistency.png',dpi=180,bbox_inches='tight')


if __name__ == '__main__':
    main()
