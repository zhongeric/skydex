"""Reproduce results offline or rebuild from the archived images with --raw."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent

def verify(work, name, tol=1e-4):
    got = pd.read_csv(work / (name+'.csv'))
    want = pd.read_csv(root / (name+'.csv'))
    pd.testing.assert_frame_equal(got, want, check_dtype=False, rtol=1e-8, atol=tol)
    print(f'OK  {name} ({len(got)} rows)', flush=True)

def verify_catalog():
    d = pd.read_csv(root/'catalog.csv')
    for year, group in d.groupby('year'):
        vals = group.pivot(index='id', columns='star', values='fluxaper6')
        meta = group[group.star==0].set_index('id').loc[vals.index]
        x = meta.minutes.to_numpy()
        outside = abs(x)>25
        ratio = vals / vals.loc[outside].median()
        y = (ratio[0]/ratio.drop(columns=0).mean(axis=1)).to_numpy()
        y = (y/np.median(y[outside])-1)*1e6
        cols = np.c_[np.ones(len(x)),x/65,-np.clip((14-abs(x))/4,0,1)]
        keep = abs(x)<=65
        depth = np.linalg.lstsq(cols[keep],y[keep],rcond=None)[0][-1]
        print("First reduction",year,"ppm",round(depth,2),"flagged",(meta.flag!=0).sum())
        assert round(depth)=={2019:1578,2025:-77}[year]

def main():
    verify_catalog()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raw', action='store_true', help='Use or download the 213 LCO and 6 TESS files')
    p.add_argument('--lco', type=Path, default=root/'lco')
    p.add_argument('--tess', type=Path, default=root/'tess')
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        for pattern in ['*.py','*.csv']:
            for source in root.glob(pattern):
                shutil.copyfile(source, work / source.name)
        def run(script, *extra):
            env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MPLCONFIGDIR=str(work/'mpl'))
            subprocess.run([sys.executable, '-B',script+'.py',*extra], check=True, cwd=work, env=env)
        if args.raw:
            run('extract', str(args.lco.resolve()))
            for year in [2019,2025]:
                verify(work,'times-'+str(year),1e-5)
            run('reduce')
            for year in [2019,2025]:
                for k in ['flux','refs']:
                    verify(work,k+'-'+str(year))
            run('space', str(args.tess.resolve()))
            for k in ['space-summary','space-events','space-controls']:
                verify(work,k)
        for script in ['analyze','stress','sensitivity']:
            run(script)
        for k in ['variants','uncertainty','curve','controls','profile','robust','geometry','correlated']:
            verify(work,k)
        events = pd.read_csv(work/'space-events.csv')
        for row in pd.read_csv(work/'space-summary.csv').itertuples():
            a = events.loc[events.sector==row.sector,'center']
            assert len(a)==row.n and (a>0).sum()==row.positive
            assert np.allclose([a.mean(),a.sem()],[row.center,row.se])
        print("OK  TESS event aggregation")
        if args.raw:
            run("graphics",str(args.lco.resolve()))
            from PIL import Image
            for name in ['field.webp','comparison.webp']:
                with Image.open(work/name) as im:
                    assert im.size == Image.open(root.parent.parent/'assets'/root.name/name).size
                print('OK  rebuilt',name)
        subprocess.run([sys.executable, str(root/"rotation.py")], check=True)
        print("All requested checks passed.")

if __name__=='__main__':
    main()
