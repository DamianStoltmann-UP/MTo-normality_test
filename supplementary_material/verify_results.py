"""Reproduce the published descriptive results directly from archived frequencies.
Run from any directory: python path/to/verify_results.py [--write]
No Monte Carlo simulation is performed. --write regenerates summary CSV files.
"""
from pathlib import Path
import argparse, hashlib, re
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
NS=(10,20,30,40,50,75,100,150,200)
PRIMARY=NS[:5]
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    d={n:pd.read_csv(ROOT/f'power_n{n}.csv',index_col=0) for n in NS}
    a={n:x.drop(index='Normalny_H0') for n,x in d.items()}
    names=list(d[10].columns)
    assert all(x.shape==(286,24) and x.index.is_unique and list(x.columns)==names for x in d.values())
    assert all(x.index.equals(d[10].index) and np.isfinite(x.to_numpy()).all() and (x.to_numpy()>=0).all() and (x.to_numpy()<=1).all() for x in d.values())
    meta=pd.read_csv(ROOT/'alternative_configurations.csv',index_col=0)
    assert meta.index.equals(a[10].index) and len(meta)==285 and meta.family.nunique()==16 and meta.group.nunique()==8
    assert not meta.family.isin(['B','BSSN']).any()
    assert [(f,g,float(m)) for f,g,m in (i.split('_') for i in meta.index)]==list(zip(meta.family,meta.group,meta.M_lab))
    # Check all exact generator parameter strings against the distributed R source.
    env=(ROOT.parent/'benchmark_env.R').read_text(encoding='utf-8')
    for i,r in meta.iterrows():
        m=re.search(r'^\s*"'+re.escape(i)+r'"\s*=\s*(?:function\(n\)\s*)?([A-Za-z0-9_]+)\((.*?)\),?\s*$',env,re.M)
        assert m is not None and m[1]==r.generator, i
        p=[v.strip() for v in m[2].split(',')]
        if p[0]=='n':p=p[1:]
        assert ','.join(p)==r.parameters_in_call_order,i
    cv=pd.read_csv(ROOT.parent/'critical_values_cache_MTo.csv',sep=';')
    mapping=pd.read_csv(ROOT/'test_name_map.csv')
    assert list(mapping.paper_test)==names
    assert len(cv)==216 and cv[['Test','n']].drop_duplicates().shape[0]==216 and set(cv.Test)==set(mapping.archive_test) and set(cv.n)==set(NS)
    assert cv.M_crit.eq(10**6).all() and cv.sig_level.eq(.05).all() and cv.crit_val.gt(0).all()
    print('Design: 285 alternatives, 16 families, 8 structural groups, 9 sample sizes, 24 tests.')
    print('Archived: 61,560 powers; 216 null frequencies; 216 full-precision critical values.')
    print('Exact R generator calls verified for all 285 alternatives.')
    print('\nAlternative count by family:\n'+meta.family.value_counts(sort=False).to_string())
    means={n:x.mean() for n,x in a.items()}
    maxima={n:x.eq(x.max(axis=1),axis=0).sum() for n,x in a.items()}
    summary=pd.DataFrame({f'mean_n{n}':means[n] for n in NS})
    for n in NS:summary[f'maxima_n{n}']=maxima[n]
    summary.index.name='test'
    g=pd.concat({n:x.groupby(meta.group).mean() for n,x in a.items()},names=['n','group'])
    fam=pd.concat({n:x.groupby(meta.family).mean() for n,x in a.items()},names=['n','family'])
    intervals=pd.cut(meta.M_lab,[-np.inf,.5,.75,.9,np.inf],right=False,labels=['M<0.5','0.5<=M<0.75','0.75<=M<0.9','M>=0.9'])
    strata=pd.concat({n:x.groupby(intervals,observed=True).mean() for n,x in a.items()},names=['n','similarity_stratum'])
    primary=pd.DataFrame({'mean_primary':pd.DataFrame(means)[list(PRIMARY)].mean(axis=1)})
    primary.index.name='test'
    null=pd.DataFrame({n:x.loc['Normalny_H0'] for n,x in d.items()})
    null.index.name='test'
    best=[]
    for n in NS:
        x=means[n]; mt=x.iloc[:16];bench=x.iloc[16:]
        best.append((n,mt.idxmax(),mt.max(),bench.idxmax(),bench.max(),(bench.max()-mt.max())*100))
    best=pd.DataFrame(best,columns=['n','best_MTo','mean_MTo','best_benchmark','mean_benchmark','gap_benchmark_minus_MTo_pp']).set_index('n')
    groups=g.iloc[:,:16].max(axis=1)-g.iloc[:,16:].max(axis=1)
    group_gap=(groups.unstack('n')*100).rename_axis(index='group')
    empirical=pd.read_csv(ROOT/'empirical_test_results.csv')
    empirical_summary=pd.read_csv(ROOT/'empirical_sample_summary.csv').set_index('dataset')
    def decisions(x):
        return np.where(x['tail'].eq('lower'),x.statistic<x.critical_value,x.statistic>x.critical_value).astype(int)
    assert len(empirical)==432 and empirical.dataset.nunique()==18 and empirical.groupby('dataset').size().eq(24).all()
    assert np.array_equal(decisions(empirical),empirical.reject) and empirical.reject.sum()==48
    assert np.array_equal(empirical.groupby('dataset').reject.sum().reindex(empirical_summary.index),empirical_summary.total_reject)
    repeat=pd.read_csv(ROOT/'independent_calibration.csv')
    assert np.array_equal(decisions(repeat),repeat.reject)
    j=empirical.merge(repeat,on=['dataset','test'],suffixes=('_original','_independent'))
    assert len(j)==72 and (j.reject_original==j.reject_independent).all()
    for _,row in pd.read_csv(ROOT/'source_sha256.csv').iterrows():
        p=ROOT/'rdata'/f'{row.dataset}.csv'
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256, p
    tables={'mean_power_and_joint_maxima':summary,'mean_power_by_group':g,
            'mean_power_by_family':fam,'mean_power_by_similarity_label':strata,
            'primary_mean_power':primary,'gaussian_size_checks':null,
            'best_mean_by_n':best,'group_gap_percentage_points':group_gap,
            'primary_mean_by_family':fam.loc[list(PRIMARY)].groupby('family').mean(),
            'primary_mean_by_similarity_label':strata.loc[list(PRIMARY)].groupby('similarity_stratum', observed=True).mean()}
    for stem,value in tables.items():
        path=ROOT/f'{stem}.csv'
        if args.write:
            value.to_csv(path,float_format='%.12g')
        else:
            saved=pd.read_csv(path,index_col=list(range(value.index.nlevels)))
            assert list(saved.index)==list(value.index),stem
            for col,savedcol in zip(value.columns,saved.columns):
                s=value[col];t=saved[savedcol]
                if pd.api.types.is_numeric_dtype(s):assert np.allclose(s,t,rtol=1e-10,atol=1e-12),stem
                else: assert s.astype(str).equals(t.astype(str)),stem
    print('\nLeading means by n:\n'+best.round(4).to_string())
    print('\nGaussian size range:',null.min().min(),null.max().max())
    print('Groups led by an MTo variant:',dict((n,int((group_gap[n]>0).sum())) for n in NS))
    print('\nPrimary mean ranking:\n'+primary.sort_values('mean_primary',ascending=False).round(4).to_string())
    print('\nJoint-maxima counts:\n'+summary.filter(like='maxima').to_string())
    print('\nPassed all checks: 432 recorded empirical decisions, 48 rejections, 72 independent calibration decisions, 18 source checksums.')
if __name__=='__main__':main()
