import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from unittest import TestCase

from cert import Logs, Scale
from phase import ORDER, U, bump, evaluate, outward, report
from study import DATA


class Phase(TestCase):
    def test_interval_operations(self):
        self.assertEqual(outward(-F(1,3),F(1,3)),[(-U)//3,U//3+1])
        self.assertEqual(bump(-1,1,0,F(1)),(0,1))
        self.assertEqual(bump(F(1),F(2),0,F(1)),(0,0))
        self.assertEqual(bump(F(1,2),F(1,2),0,F(1)),(F(3,4)**ORDER,)*2)

    def test_zero_frequency_bracket_small(self):
        s=Scale(Logs(),3,10)
        a,b=evaluate(s,[])
        self.assertEqual(a,(0,0))
        with localcontext() as ctx:
            ctx.prec=70
            X=1/(Decimal(2).ln()-Decimal("0.3")*Decimal(10).ln())
            sample=Decimal(0)
            for k in range(2*s.x,3*(s.x+1)):
                t=(k/X-Decimal("2.5"))/Decimal("0.49")
                sample+=max(0,1-t*t)**ORDER/X
            # Independently integrate the degree-16 polynomial by expansion.
            from math import comb
            integral=sum(Decimal((-1)**j*2*comb(ORDER,j))/(2*j+1) for j in range(ORDER+1))
            mass=integral*Decimal("0.375")/Decimal(10).ln()
            self.assertLess(b[0],F(sample*mass))
            self.assertLess(F(sample*mass),b[1])

    def test_data(self):
        layers=list(map(json.loads,(DATA/"layers.jsonl").read_text().splitlines()))
        rows=list(report(layers))
        self.assertEqual(rows,list(map(json.loads,(DATA/"phase.jsonl").read_text().splitlines())))
        self.assertEqual([r["J"] for r in rows if r["block_T"][0]>0],[6,7,9])
        # Check the physical-space weights independently at higher precision.
        with localcontext() as ctx:
            ctx.prec=120
            for layer,row in zip(layers,rows):
                L=Decimal(2).ln()-Decimal(layer["p"])*Decimal(10).ln()/layer["q"]
                total=Decimal(0)
                for hit in layer["hits"]:
                    k=Decimal(hit["k"])
                    u=k*L
                    z=k*(k*Decimal(2).ln()-hit["m"]*Decimal(10).ln()-k.ln())
                    v=(u-Decimal("2.5"))/Decimal("0.49")
                    w=(z-Decimal("0.5"))/Decimal("0.375")
                    total+=u*max(0,1-v*v)**8*max(0,1-w*w)**8
                lo,hi=row["block_T"]
                self.assertLessEqual(lo,total*U)
                self.assertGreaterEqual(hi,total*U)
