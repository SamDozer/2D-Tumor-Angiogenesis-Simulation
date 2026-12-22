"""Run with --simulate to regenerate all eight cases, or without it to check saved data."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys, csv, json, platform
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import angiogenesis as ag

archive={'000':'blocked','111':'active','110':'chemotaxis_only','001':'growth_only'}
old=np.genfromtxt(here.parent/'results'/'switch_model16.csv',delimiter=',',names=True)
def settings(k):
    d,t,b=map(int,k)
    # 400 cells along the parent vessel, so the tumour never touches the ends of the box
    return dict(height=400, D_V=.05*d, chi=5.*t, beta=1.*b)


def main():
    runs={}
    rows=[]
    if '--simulate' in sys.argv:
        pool=ProcessPoolExecutor(7)
        jobs={f'{i:03b}':pool.submit(ag.run_angiogenesis_switch,**settings(f'{i:03b}')) for i in range(8)}
    for i in range(8):
        k=f'{i:03b}'
        d,t,b=map(int,k)
        args=settings(k)
        path=here/f'{k}.csv'
        if '--simulate' in sys.argv:
            out=jobs[k].result()
            for field in ('n','c','g','Vn'):
                if not np.isfinite(out[field]).all() or out[field].min()<0:
                    raise ValueError((k,field))
            np.savetxt(path,np.array([out[j] for j in ('t','mass','front','vessels','mean_c')]).T,
                       delimiter=',',header='time,mass,front,vessels,mean_c',comments='')
        r=runs[k]=np.genfromtxt(path,delimiter=',',names=True)
        np.testing.assert_array_equal(r['time'],old['t'])
        if k in archive:
            for name in ('mass','vessels','mean_c'):
                np.testing.assert_allclose(r[name],old[archive[k]+'_'+name],atol=5.01e-6,rtol=0)
        if not b:
            np.testing.assert_allclose(r['vessels'],200.,rtol=1e-10)
        x=r['front']
        keep=(x>=10)&(x<=40)&(r['time']<=150)
        slope=np.polyfit(r['time'][keep],x[keep],1)[0] if keep.sum()>=3 else np.nan
        m=r['mass'][-1]
        rows.append([args['D_V'],args['chi'],args['beta'],m,m/runs['000']['mass'][-1],slope,keep.sum(),x[-1]])
        print(k,round(m,3),round(rows[-1][4],4),round(slope,4),x[-1])
    np.testing.assert_allclose(runs['111']['front'],old['active_vessel_front_x'],equal_nan=True)
    with (here/'summary.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['D_V','chi','beta','mass_300','fold_vs_blocked','slope_10_40_by_t150','n_fit','front_300'])
        w.writerows(rows)
    if '--simulate' in sys.argv:
        meta=dict(solver_sha256=ag.CODE_SHA256,python=platform.python_version(),numpy=np.__version__,
                  parameters='run_angiogenesis_switch defaults with height = 400 and D_V, chi and beta in summary.csv',
                  seed=None, key='diffusion, chemotaxis, growth. 1 = default, 0 = disabled')
        (here/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    from figure import draw
    draw(here,runs)


if __name__=='__main__':
    main()
