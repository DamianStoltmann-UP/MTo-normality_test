"""Recompute the complete power summaries and check the recorded empirical decisions."""
from pathlib import Path
import hashlib
import pandas as pd
import numpy as np
root=Path(__file__).parent
d={n:pd.read_csv(root/f'power_n{n}.csv',index_col=0) for n in (10,20)}
a={n:x.drop(index='Normalny_H0') for n,x in d.items()}
assert all(x.shape==(331,24) for x in d.values())
assert a[10].index.equals(a[20].index) and a[10].columns.equals(a[20].columns)
meta=pd.DataFrame([i.split('_') for i in a[10].index],index=a[10].index,columns=['family','group','M'])
meta.M=meta.M.astype(float)
assert len(meta)==330 and meta.family.nunique()==18 and meta.group.nunique()==8
print('Alternative configurations per family:')
print(meta.family.value_counts(sort=False).to_string())
print('Null rejection frequency ranges:')
for n,x in d.items():
    print(n,x.loc['Normalny_H0'].min(),x.loc['Normalny_H0'].max())
means={n:x.mean() for n,x in a.items()}
maxima={n:x.eq(x.max(axis=1),axis=0).sum() for n,x in a.items()}
s=pd.DataFrame({f'mean_n{n}':means[n] for n in (10,20)})
for n in (10,20): s[f'maxima_n{n}']=maxima[n]
recorded=pd.read_csv(root/'mean_power_and_joint_maxima.csv',index_col=0)
assert s.index.equals(recorded.index)
assert np.allclose(s.to_numpy(),recorded.to_numpy())
g=pd.concat({n:x.groupby(meta.group).mean() for n,x in a.items()},names=['n','group'])
stored=pd.read_csv(root/'mean_power_by_group.csv',index_col=[0,1])
assert np.allclose(g.to_numpy(),stored.to_numpy())
print('\nMean powers and counts of joint maxima:')
print(s.to_string())
for n,x in a.items():
    tied=(x.eq(x.max(axis=1),axis=0).sum(axis=1)>1).sum()
    print(f'n={n}: {tied} configurations have tied maxima; {len(x[meta.M>=.9])} high-overlap labels')
    print(x[meta.M>=.9].mean().sort_values(ascending=False).head(5))
emp=pd.read_csv(root/'empirical_test_results.csv')
summary=pd.read_csv(root/'empirical_sample_summary.csv').set_index('dataset')
assert len(emp)==432 and emp.dataset.nunique()==18 and emp.groupby('dataset').size().eq(24).all()
def decisions(x):
    return np.where(x['tail'].eq('lower'),x.statistic<x.critical_value,x.statistic>x.critical_value).astype(int)
assert np.array_equal(decisions(emp),emp.reject)
assert emp.reject.sum()==48
assert np.array_equal(emp.groupby('dataset').reject.sum().reindex(summary.index),summary.total_reject)
repeat=pd.read_csv(root/'independent_calibration.csv')
assert np.array_equal(decisions(repeat),repeat.reject)
joined=emp.merge(repeat,on=['dataset','test'],suffixes=('_original','_independent'))
assert len(joined)==72 and (joined.reject_original==joined.reject_independent).all()
for _,row in pd.read_csv(root/'source_sha256.csv').iterrows():
    p=root/'rdata'/f'{row.dataset}.csv'
    assert hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256, p
print('\nAll numerical checks passed, including the 432 empirical decisions, 72 independent checks and source file checksums.')
