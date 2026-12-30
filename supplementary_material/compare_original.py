"""Optional provenance audit against the author's original, unfiltered input files.
Usage: python compare_original.py "Analizy MTo.txt" original_critical_values.csv
The original files themselves are not required for the replication package.
"""
from pathlib import Path
import csv, re, sys, hashlib
from decimal import Decimal
import pandas as pd
ROOT=Path(__file__).resolve().parent
def read_cache(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        return {(r['Test'],int(r['n'])):Decimal(r['crit_val']) for r in csv.DictReader(f,delimiter=';') if Decimal(r['M_crit'])==10**6 and Decimal(r['sig_level'])==Decimal('0.05')}
def main():
    if len(sys.argv)!=3:raise SystemExit(__doc__)
    raw,cache=map(Path,sys.argv[1:])
    count=0; sizes=[]
    for part in re.split(r'(?m)^sig=',raw.read_text(encoding='utf-16'))[1:]:
        lines=part.splitlines(); n=int(re.search(r'n=\s*(\d+)',lines[0])[1]);sizes.append(n)
        records=[l.strip('\t ').split('\t') for l in lines[1:] if l.strip()]
        selected=[r for r in records[1:] if not r[0].startswith(('B_', 'BSSN_'))]
        with open(ROOT/f'power_n{n}.csv',newline='') as f:
            archived=list(csv.reader(f))
        raw_names=list(pd.read_csv(ROOT/'test_name_map.csv').archive_test)
        assert records[0][1:]==raw_names
        assert len(selected)==len(archived)-1==286
        for r,s in zip(selected,archived[1:]):
            assert r[0]==s[0]
            assert list(map(Decimal,r[1:]))==list(map(Decimal,s[1:]))
            count+=len(r)-1
    assert sizes==[10,20,30,40,50,75,100,150,200] and count==61776
    c=read_cache(cache); archived=read_cache(ROOT.parent/'critical_values_cache_MTo.csv')
    assert c==archived and len(c)==216
    print(f'PASS: exact decimal equality of {count:,} archived frequencies and all {len(c)} full-precision critical values.')
    for f in (raw,cache):
        print(f'{f.name}: SHA-256 {hashlib.sha256(f.read_bytes()).hexdigest()}')
if __name__=='__main__':main()
