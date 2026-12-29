import json
from fractions import Fraction as F
from math import gcd
from unittest import TestCase

from blocks import cube_root
from cert import I, Logs, Scale, power_floor
from isolation import original_block, true_block
from study import DATA
from tangents import UNIT, candidate, directions, profiles


class Tangents(TestCase):
    def test_stationary_cone_and_inverse_coefficients(self):
        l = Logs(192)
        cmin, cmax = F(434, 1000), F(435, 1000)
        self.assertLess(cmin, F(l.S, l.ten.hi))
        self.assertGreater(cmax, F(l.S, l.ten.lo))
        xmin, xmax, umin, umax = F(104, 100), F(112, 100), F(201, 200), F(104, 100)
        # T^2 >= 100. Control -x K' on the negative t support.
        self.assertGreater(xmin*cmin*F(4, 100)/umax**2, F(16, 1000))
        self.assertLess(xmax*cmax*F(9, 100)/(umin*(umin-F(9, 10000))), F(44, 1000))
        self.assertLess(F(46, 1000)*umax**2/(cmin*xmin), F(111, 1000))
        self.assertLess(cmax*xmax*F(615, 1000), F(300, 1000))
        self.assertLess(cmax*xmax*F(1, 1000)/(3*umin**3), F(17, 100000))
        # Write t-t_* = a z + b z^2 + d z^3. Test the z^2,z^3,z^4
        # coefficients of psi(t)-psi(t_*) against z^2/2 exactly.
        for u, sqrt_c, T2 in [(F(51, 50), F(13, 20), 100), (F(101, 100), F(2, 3), 137)]:
            c = sqrt_c**2
            a, b, d = u/sqrt_c, u/(3*c*T2), u/(36*sqrt_c**3*T2**2)
            p2, p3, p4 = c/u**2, -2*c/(T2*u**3), 6*c/(T2**2*u**4)
            self.assertEqual(p2*a**2, 1)
            self.assertEqual(p2*a*b+p3*a**3/6, 0)
            self.assertEqual(p2*(b*b+2*a*d)/2+p3*a*a*b/2+p4*a**4/24, 0)

    def test_direct_denominator_scan(self):
        # Check both the j range and the residue step by scanning every q.
        l = Logs(192)
        P, Q = list(l.lowers(5))[-1]
        N = Q**2
        direct = set()
        H = cube_root(N**2)
        for q in range(H, 2*H):
            if not 26**3*N**2 < (25*q)**3 < 28**3*N**2:
                continue
            # X > N, so 0 < q alpha - p < q/N < 1.
            p = (l.two*q).floor_ratio(l.ten)
            L = l.two*q-l.ten*p
            if gcd(p, q) == 1 and 201*N*L.hi < 200*q*l.S and 26*N*L.lo > 25*q*l.S:
                direct.add((p, q))
        self.assertEqual(len(direct), 2)
        self.assertEqual(set(directions(l, P, Q)), direct)

    def test_snapshot_and_independent_powers(self):
        data = (DATA/"tangents.jsonl").read_text(encoding="utf-8")
        rows = [json.loads(s) for s in data.splitlines()]
        self.assertEqual([r["index"] for r in rows], list(range(7, 12)))
        self.assertEqual([sum(r[key] for r in rows)
                          for key in ("directions", "below", "hits", "above")],
                         [15890, 34, 0, 35])
        l = Logs(352)
        for r in rows:
            N = r["Q"]**2
            self.assertEqual(len(r["points"]), r["below"]+r["above"]+r["hits"])
            for z in r["points"]:
                k, m, p, q = (z[key] for key in ("k", "m", "p", "q"))
                self.assertEqual(z["h"], q*m-p*k)
                self.assertEqual((z["a"], z["b"]), original_block(k))
                self.assertEqual(q, z["q0"])
                self.assertGreater(q, z["b"]+1-z["a"])
                self.assertTrue(26**3*N**2 < (25*q)**3 < 28**3*N**2)
                L = l.two*q-l.ten*p
                self.assertTrue(201*N*L.hi < 200*q*l.S and 26*N*L.lo > 25*q*l.S)
                offset = max(abs(k*u-l.S*q) for u in (L.lo, L.hi))
                self.assertLess((10*offset)**3, N**2*L.lo**3)
                d = l.two*k-l.ten*m-l.ln(k)
                self.assertLess((100*max(abs(d.lo), abs(d.hi)))**3*N**2, l.ten.lo**3)
                self.assertEqual((d*UNIT).floor_ratio(l.ln(k+1, k)), z["position_lo_40"])
                gap = power_floor(k, m, 240)-k
                self.assertEqual(gap, z["floor_gap"])
                for e in (0, 1):
                    self.assertEqual(z["J"+str(e)], [0, 0] if gap < e else None)

    def test_rebuild_ninth_patch(self):
        r, = profiles((9,), 288)
        self.assertEqual([s["floor_gap"] for s in r["points"]], [-3593, 4243])

    def test_quadratic_sufficient_condition_on_a_known_hit(self):
        # Targeted control only. This N was selected using an existing hit.
        rows = (DATA/"isolation.jsonl").read_text(encoding="utf-8").splitlines()
        z = next(t for t in map(json.loads, rows) if t["index"] == 24)
        k, p, q, h = (z[key] for key in ("k", "p", "q", "h"))
        N = k*10000//10051
        l = Logs(352)
        S, s = l.S, Scale(l, p, q)
        self.assertTrue(26**3*N**2 < (25*q)**3 < 28**3*N**2)
        self.assertTrue(201*N*s.L.hi < 200*q*S and 26*N*s.L.lo > 25*q*S)
        self.assertEqual(candidate(s, N)[:3], (k, z["m"], h))
        # R = (q*(1-ln X) - h ln 10 + (q-k L)^2/(2q))/ln 10.
        logx = I(l.ln(q*S, s.L.hi).lo, l.ln(q*S, s.L.lo).hi)
        off = I(q*S, q*S)-s.L*k
        self.assertTrue(off.positive())
        num = ((I(S, S)-logx)*q-l.ten*h)*(2*q*S)+I(off.lo**2, off.hi**2)
        den = l.ten*(2*q*S)
        root = cube_root(N)
        self.assertEqual((num*(root*10**9)).floor_ratio(den), 195404018)
        self.assertEqual((num*((root+1)*10**9)).floor_ratio(den), 195404019)
        block = true_block(k)
        self.assertEqual((block["q"], block["J0"], block["J1"]), (q, None, (0, 0)))
