"""Rebuild the current SU(3) K and normalized fourth-moment candidate figures."""
import argparse,json,os
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
COLORS={'6':'#155477','7':'#9b3b19','9':'#075a3e','10':'#142d45'}

def axes(title,xlabel,ylabel,xrange,yrange,title_size):
    plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'stix',
        'font.size':18,'axes.labelsize':20,'xtick.labelsize':18,'ytick.labelsize':18,
        'text.color':'#101010','axes.labelcolor':'#101010','axes.edgecolor':'#101010',
        'xtick.color':'#101010','ytick.color':'#101010','axes.linewidth':1.2,
        'axes.unicode_minus':False,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(8.6,6.6))
    fig.subplots_adjust(left=.155,right=.965,bottom=.31,top=.9)
    ax.set(xlim=xrange,ylim=yrange,xlabel=xlabel,ylabel=ylabel)
    ax.set_title(title,fontsize=title_size,fontweight='normal',color='black',pad=14)
    ax.set_xticks([.3,.5,.75,1,1.25,1.5])
    ax.set_xticklabels(['0.3','0.5','0.75','1.0','1.25','1.5'])
    ax.tick_params(width=1.15,length=5.5,pad=5)
    ax.xaxis.labelpad=9;ax.yaxis.labelpad=10
    ax.grid(color='#dce0e3',lw=.65)
    ax.spines[['top','right']].set_visible(False)
    return fig,ax

def save(fig,ax,destination,stem):
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    assert all(not item.get_window_extent(renderer).overlaps(
        ax.xaxis.label.get_window_extent(renderer)) for item in fig.legends)
    assert all(line.get_marker() in [None,'None',''] and line.get_linestyle()=='-' for line in ax.lines)
    for extension in ['png','svg','pdf']:
        fig.savefig(destination/(stem+'.'+extension),dpi=360,facecolor='white')
    plt.close(fig)

def draw(data,destination):
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
    assert data['CandidateOnly'] and not data['StrictDualBoundsCertified']
    fig,ax=axes(r'$SU(3)$ BFSS bootstrap',r'$x_2=\langle\mathrm{tr}\,X_I X_I\rangle/9$',
                r'$K=\langle\mathrm{tr}\,P_I P_I\rangle/18$',data['XRange'],data['KRange'],20)
    for level in ['6','7','9','10']:
        ax.plot(*zip(*data['KCurves'][level]),color=COLORS[level],lw=2.25 if level=='10' else 2,marker=None)
    fig.legend(handles=[Line2D([],[],color=COLORS[l],lw=2,label='level '+l) for l in ['6','7','9']],
        loc='lower center',bbox_to_anchor=(.55,.063),ncol=3,frameon=False,fontsize=17.5,handlelength=1.65,columnspacing=1.25)
    fig.legend(handles=[Line2D([],[],color=COLORS['10'],lw=2.25,label='level 10')],
        loc='lower center',bbox_to_anchor=(.55,.002),frameon=False,fontsize=17.5,handlelength=1.65)
    save(fig,ax,destination,'SU3-K-complete')
    fig,ax=axes(r'$SU(3)$ bootstrap: fourth radial moment',r'$x_2=\langle R^2\rangle/27$',
                r'$\langle R^4\rangle/729$',data['XRange'],data['R4Range'],18)
    x=np.linspace(*data['XRange'],600);ax.plot(x,x*x,color='#505860',lw=1.25)
    for name in ['level6-lower','level6-upper','level10-lower','level10-upper']:
        path=data['R4Curves'].get(name,[])
        if path:
            level='6' if name.startswith('level6-') else '10'
            ax.plot(*zip(*path),color=COLORS[level],lw=2 if level=='6' else 2.25,marker=None)
    fig.legend(handles=[Line2D([],[],color=COLORS[l],lw=2,label='level '+l) for l in ['6','10']],
        loc='lower center',bbox_to_anchor=(.55,.06),ncol=2,frameon=False,fontsize=17.5,handlelength=1.65,columnspacing=1.4)
    save(fig,ax,destination,'SU3-R2-R4-complete')
    return {'KLevels':[6,7,9,10],'R4Levels':[6,10],'Markers':False,'AllCurvesSolid':True,
            'RightEndpoint':data['RightEndpoint'],'StrictBoundsCertified':False}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=ROOT/'results/ch04/su3_complete/figure-data.json')
    parser.add_argument('--output',type=Path,default=Path(os.environ.get('BFSS_FIGURE_OUTPUT',ROOT/'outputs/finite-n')))
    args=parser.parse_args();result=draw(json.loads(args.data.read_text(encoding='utf-8')),args.output)
    (args.output/'figure-status.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'Passed':True,'Output':str(args.output),'StrictBoundsCertified':False}))

if __name__=='__main__':main()
