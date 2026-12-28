"""Check the four targets and recalculate the energy of the 600-molecule cluster."""
import argparse, sys, json, hashlib, subprocess
from pathlib import Path
from decimal import Decimal as D
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'checker'))
from score import SIZES, MARGINS, check, compare_to_reference
from water_energy import read_json, energy, E
from decimal_check import decimal_reference


def run(decimal_test=False,tests=False):
    data=json.loads((ROOT/'records.json').read_text(encoding='ascii'))['records']
    if set(data)!=set(SIZES):
        raise ValueError('incomplete manifest')
    for name,n in SIZES.items():
        record=data[name]
        if D(record['lower'])-MARGINS[n]!=D(record['target_upper']) or D(record['margin_kJ'])!=MARGINS[n]:
            raise ValueError(f'bad target at {name}')
        print(name,'target',record['target_upper'],flush=True)
        if n!=600:
            if record['file'] is not None:raise ValueError('unexpected path')
            continue
        path=ROOT/f'references/free_{n}.json'
        if path!=ROOT/record['file'] or hashlib.sha256(path.read_bytes()).hexdigest()!=record['sha256']:
            raise ValueError(f'file mismatch at {name}')
        p=read_json(path)
        res=check(name,p)
        if any(res[k]!=record[k] for k in res) or compare_to_reference(res)['comparison']!='match':
            raise ValueError(f'score mismatch at {name}')
        if record['margin_kJ']!=(str(MARGINS[n]) if n in MARGINS else None):
            raise ValueError(f'margin mismatch at {name}')
        if decimal_test:
            lo,hi=energy(p)
            v=decimal_reference(p)
            if not D(lo)/E<=v<=D(hi)/E:
                raise ValueError(f'decimal check failed at {name}')
        print(name,res['score'],flush=True)
    print('Verified all four targets and the energy of the 600-molecule cluster.'+(' The 70-digit calculation agrees.' if decimal_test else ''),flush=True)
    if tests:
        subprocess.run([sys.executable,'-IB',str(ROOT/'tests/test_checker.py'),'-v'],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tests',action='store_true')
    p.add_argument('--decimal',action='store_true')
    a=p.parse_args()
    run(a.decimal,a.tests)
