"""Regression tests for the free water cluster verifier."""
import sys,unittest,subprocess,tempfile,json,random
from pathlib import Path
from decimal import Decimal as D
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'checker'))
from score import check,read_json,compare_intervals,SIZES
from water_energy import energy,GRID,E,validate
from decimal_check import decimal_reference

class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=read_json(base/'references/free_600.json')

    def test_each_target(self):
        records=json.loads((base/'records.json').read_text())['records']
        for name,n in SIZES.items():
            r=records[name]
            t=D(r['target_upper'])
            self.assertTrue(compare_intervals(n,r,{'lower':t,'upper':t})['improved'])
            self.assertFalse(compare_intervals(n,r,{'lower':t,'upper':t+D('1e-12')})['improved'])
            self.assertEqual(compare_intervals(n,r,r)['comparison'],'match')

    def test_domain(self):
        self.assertEqual(list(SIZES.values()),[90,123,293,600])
        for item in [self.p[:-1],self.p+[self.p[0]],self.p[:1]*600]:
            with self.assertRaises(ValueError):check('free-600',item)

    def test_last_contact(self):
        with self.assertRaises(ValueError):check('free-600',self.p[:-1]+[self.p[-2]])

    def test_invalid_quaternion_and_box(self):
        for i,k in [(0,1000*GRID+1),(2,-1000*GRID-1),(3,2*GRID),(5,False),(0,1.0)]:
            p=self.p[-1].copy();p[i]=k
            with self.assertRaises(ValueError):check('free-600',self.p[:-1]+[p])
        for offset in (-100,100):validate([[0,0,0,GRID+offset,0,0,0]],1)
        for offset in (-101,101):
            with self.assertRaises(ValueError):validate([[0,0,0,GRID+offset,0,0,0]],1)

    def test_edges(self):
        old={'lower':'-40000.000000000003','upper':'-40000.000000000000'}
        for gain,kind in [('1e-9','match'),('.249999999999','below_margin'),('.25','improved'),('-0.5','worse')]:
            new={'lower':str(D(old['lower'])-D(gain)-D('1e-12')),'upper':str(D(old['lower'])-D(gain))}
            self.assertEqual(compare_intervals(600,old,new)['comparison'],kind)

    def test_pair_floor(self):
        for delta in [-1,0,1]:
            q=[[0,0,0,GRID,0,0,0],[23*GRID//10+delta,0,0,GRID,0,0,0]]
            if delta<0:
                with self.assertRaises(ValueError):energy(q)
            else:
                lo,hi=energy(q);self.assertTrue(D(lo)/E<=decimal_reference(q)<=D(hi)/E)

    def test_adversarial_pairs(self):
        rng=random.Random(632911)
        for i in range(120):
            def quat():
                a=[rng.gauss(0,1) for _ in range(4)]
                scale=(GRID+rng.choice([-99,0,99]))/sum(x*x for x in a)**.5
                return [round(x*scale) for x in a]
            delta=[23*GRID//10,23*GRID//10+1,31589*GRID//10000,1999*GRID][i%4]
            p=[[-1000*GRID,0,0,*quat()],[-1000*GRID+delta,i%2,0,*quat()]]
            validate(p,2);a,b=energy(p)
            self.assertTrue(D(a)/E<=decimal_reference(p)<=D(b)/E)

    def test_cli_malformed(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'input.json'
            for data in ['[]','Infinity','[1.2]','[]'+' '*2000000,'NaN','[true]','[1e50]']:
                f.write_text(data)
                result=subprocess.run([sys.executable,'-IB',str(base/'checker/score.py'),'free-600',str(f),'--require-improvement'],capture_output=True)
                self.assertEqual(result.returncode,1)
                self.assertFalse(json.loads(result.stdout)['valid'])

    def test_exact_symmetries(self):
        p=self.p[:17]
        q=[[x+871*GRID,y-609*GRID,z+241*GRID,*rest] for x,y,z,*rest in p]
        for r in [p[::-1],q,[u[:3]+[-v for v in u[3:]] for u in p],
                  [u[:3]+[-u[6],u[5],-u[4],u[3]] for u in p]]:
            self.assertEqual(energy(p),energy(r))

if __name__=='__main__':unittest.main()
