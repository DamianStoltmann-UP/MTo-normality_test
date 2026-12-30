from empirical_analysis import *
def main():
    cases=[c for c in make_cases() if c['name'] in ('USArrests','cars','ToothGrowth')]
    args=[(case,1000000,SEED+500+i) for i,case in enumerate(cases)]
    with ProcessPoolExecutor(max_workers=3) as ex: results=list(ex.map(worker,args))
    a=pd.DataFrame([r for rr,_ in results for r in rr])
    b=pd.read_csv(ROOT/'empirical_test_results.csv')
    c=b.merge(a,on=['dataset','test'],suffixes=('_original','_independent'))
    print(c[c.reject_original.ne(c.reject_independent)].to_string(index=False))
    a.to_csv(ROOT/'independent_calibration.csv',index=False,float_format='%.12g')
if __name__=='__main__': main()
