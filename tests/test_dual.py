"""Cross-check the signed window, phase convention and arithmetic partition."""
import json
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, gcd
from unittest import TestCase

from cert import Scale
from dual_bounds import Ball, PI, S, LOGS, LN2, LN10, ONE, ZERO, turns
from dual import (A, MID, BETA, branches, bump_transform, experiment, physical_w,
                  spectral)
from study import DATA

DPI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")


def cosd(x):
    term = total = D(1)
    for j in range(1,65):
        term *= -x*x/((2*j-1)*(2*j))
        total += term
    return total


def convolution(t, derivative):
    # Direct integration of G(x)G^(derivative)(x-t) with rational coefficients.
    a = F(3,4)
    lo,hi = t-a,a
    total = 0
    for i in range(4):
        for j in range(4):
            coef = comb(3,i)*comb(3,j)*(-1)**(i+j)/a**(2*i+2*j)
            n = 2*j
            if derivative:
                coef *= n*(n-1)
                n -= 2
            for k in range(n+1):
                m = 2*i+k+1
                total += coef*comb(n,k)*(-t)**(n-k)*(hi**m-lo**m)/m
    return total


class Dual(TestCase):
    def enclosed(self, b, x):
        self.assertLessEqual(F(b.lo,S), F(x))
        self.assertLessEqual(F(x), F(b.hi,S))

    def test_angles(self):
        self.enclosed(PI,DPI)
        with localcontext() as ctx:
            ctx.prec = 85
            for i in (-10**9,-40,-4,0,2,37,10**9):
                c,s = turns((ONE*i)/8)
                x = DPI*(i%8)/4
                self.enclosed(c,cosd(x))
                self.enclosed(s,cosd(x-DPI/2))

    def test_spline_against_integral(self):
        for t in (F(0),F(1,4),F(1),F(5,4),F(3,2)):
            b = spectral((ONE*t.numerator)/t.denominator)
            value = F(81,400)*convolution(t,0)+convolution(t,2)/(4*F(DPI)**2)
            self.enclosed(b,value)
        self.assertTrue(spectral(ZERO).positive())

    def test_signed_kernel(self):
        self.enclosed(bump_transform(ZERO),F(24,35))
        self.enclosed(physical_w(ZERO),0)
        self.enclosed(physical_w(A),0)
        self.assertTrue(physical_w(MID).positive())
        self.assertFalse(physical_w(ONE).positive())
        with localcontext() as ctx:
            ctx.prec = 95
            for i in (1,4,16,39,-6):
                arg = D(i)/8
                v = 3*DPI*arg/2
                # Independent cosine-moment series, including large arguments.
                term = val = D(24)/35
                for j in range(110):
                    term *= -v*v/((2*j+2)*(2*j+9))
                    val += term
                self.enclosed(bump_transform((ONE*i)/8), val)

    def test_single_candidate_and_harmonics(self):
        s = Scale(LOGS,3,10)
        with localcontext() as ctx:
            ctx.prec = 75
            alpha = D(2).ln()/D(10).ln()
            eta = (2*alpha+D(3)/10)/3
            x = 1/(D(2).ln()-D(3)*D(10).ln()/10)
            expected = {}
            for ell in range(1,int(D("4.5")*D(10).ln()*x)+1):
                nu = int(ell*eta)
                delta = ell*alpha-nu
                if 0 < ell*eta-nu < ell/(6*D(10).ln()*x) and delta < D("1.5"):
                    expected[ell] = nu
            observed = list(branches(s))
            self.assertEqual(len(observed),len(expected))
            pairs = {(ell,nu):j for ell,nu,j,_ in observed}
            for ell,nu,j,sigma in observed:
                self.assertEqual(expected[ell],nu)
                self.enclosed(sigma,ell*D(2).ln()-nu*D(10).ln())
                g = gcd(ell,nu)
                if j == 1 and g > 1:
                    self.assertEqual(pairs[ell//g,nu//g],0)

    def test_signed_snapshot_and_phase_sign(self):
        records = list(map(json.loads,(DATA/"dual.jsonl").read_text().splitlines()))
        self.assertEqual(experiment(3,10),records[0])
        # Independently evaluate the first full stationary sum using Decimal.
        with localcontext() as ctx:
            ctx.prec = 74
            c = 1/D(10).ln()
            alpha = D(2).ln()*c
            x = c/(alpha-D("0.3"))
            total = [D(0),D(0)]
            for ell,nu,j,_ in branches(Scale(LOGS,3,10)):
                t = ell*alpha-nu
                u = c*ell/(x*t)
                y = t/D("1.5")
                # Use the separate convolution test above to check this polynomial.
                k0 = 512*(1-y)**7*(5*y**6+35*y**5+101*y**4+147*y**3+101*y**2+35*y+5)/5005
                k2 = 4096*(1-y)**5*(10*y**6+50*y**5+95*y**4+75*y**3+7*y**2-5*y-1)/1155
                amp = D("0.2025")*k0 + k2/(4*DPI**2)
                V = u*max(D(0),1-((u-D("2.5"))/D("0.49"))**2)**8
                phase = c*ell*(1-(x*u).ln())+D("0.125")-D("0.45")*t
                total[j] += 2*V*(c/ell).sqrt()*amp*cosd(2*DPI*(phase%1))
            for val,(lo,hi) in zip(total,records[0]["twice_real"]):
                self.assertLessEqual(lo,val*2**56)
                self.assertGreaterEqual(hi,val*2**56)
            for row in records:
                self.assertLess(row["physical"][1],0)
                self.assertGreater(row["main"][0],0)

    def test_periodization_for_one_k(self):
        # Compare an exact finite Fourier series with the signed physical sum.
        # k=950 has a nontrivial negative nearest contribution.
        k = 950
        ell_count = (BETA*k*LN10).floor()
        ln = LOGS.ln(k)
        delta = LN2*k - LN10*283 - Ball(ln.lo,ln.hi)
        z = delta*k
        self.assertLess(max(abs(delta.lo),abs(delta.hi))*2,LN10.lo)
        estimate = spectral(ZERO)
        for ell in range(1,ell_count+1):
            xi = (ONE*ell)/(LN10*k)
            cs,_ = turns((z-MID)*xi)
            estimate = estimate + 2*spectral(xi)*cs
        estimate = estimate/(LN10*k)
        nearest = physical_w(z)
        self.assertLess(estimate.hi,nearest.lo)
        self.assertGreater(estimate.lo,(nearest-3*ONE/k**6).hi)

    def test_parabola_difference_identity(self):
        # t=2x+3y, s=x+2y form unimodular coordinates. Put s=t^2+2t.
        u,v = 2,3
        ts = [1,3,5,12]
        ss = [z*z+2*z for z in ts]
        xs = [2*z-3*r for z,r in zip(ts,ss)]
        ys = [-z+2*r for z,r in zip(ts,ss)]

        def dd(a,b):
            if b == a:
                return F(ys[a])
            return (dd(a+1,b)-dd(a,b-1))/(xs[b]-xs[a])

        l0,l1,l2 = (u+v*dd(i,i+1) for i in range(3))
        bracket = -l0*l1/dd(0,2)+v*(ts[3]-ts[2])
        self.assertEqual(bracket*dd(0,3)+v*(l0*dd(1,3)+dd(0,2)*l2),0)
        l02 = u+v*F(ys[2]-ys[0],xs[2]-xs[0])
        self.assertEqual(abs(dd(0,2)/(l0*l1*l02)),1)
