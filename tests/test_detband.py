import json
from fractions import Fraction as F
from math import gcd
from unittest import TestCase

from cert import I, Logs
from detband import BITS, N, Q, profiles
from study import DATA


class DeterminantBandTests(TestCase):
    def test_complete_slice(self):
        rows = [json.loads(s) for s in (DATA/"detband.jsonl").read_text().splitlines()]
        self.assertEqual(rows, list(profiles()))
        wanted = {(p, n, m) for p in (930099, 951405)
                  for n in range(2251, 2267) for m in range(2361, 2377)
                  if gcd(n, 48) == gcd(m, 88) == 1}
        self.assertEqual({(s["p"], s["n"], s["m"]) for s in rows}, wanted)
        self.assertEqual(len(rows), 70)
        self.assertEqual(sum(s["flip"] for s in rows), 27)
        self.assertEqual((min(s["determinant"] for s in rows),
                          max(s["determinant"] for s in rows)), (84088, 85816))

    def test_phase_and_log_at_higher_precision(self):
        logs = Logs(320)
        S, unit = logs.S, 1 << BITS

        def phase(d, r):
            M = logs.two*d-logs.ten*r
            logx = I(logs.ln(d*S, M.hi).lo, logs.ln(d*S, M.lo).hi)
            return (I(S, S)-logx)*d

        for row in profiles():
            d, r = row["j"]
            a, b = (-v for v in row["other"])
            self.assertEqual(a*r-d*b, row["determinant"])
            self.assertEqual((gcd(d, r), gcd(a, b)), (1, 1))
            self.assertEqual(d*row["p"]-r*row["q"], 48)
            self.assertEqual(a*row["p"]-b*row["q"], 88)
            diff = phase(d, r)+phase(a, b)-phase(d+a, r+b)
            self.assertEqual((diff*unit).floor_ratio(logs.ten), row["residual"][0])
            k = row["center"]
            # Combine the logarithms before dividing by ln 10.
            val = logs.ln(k*Q-d, k*Q)*(-a)-logs.ln(k*Q+a, k*Q)*d
            self.assertEqual((val*unit).floor_ratio(logs.ten), row["log_shift"][0])
            num = I(S, S)*(unit*d*a*(d+a))
            self.assertEqual(num.floor_ratio(logs.ten*(2*N*k*k)), row["cubic"][0])
            for key in ("cos_pair", "cos_lag"):
                lo, hi = row[key]
                self.assertGreater(lo*hi, 0)
            self.assertEqual(row["flip"], row["cos_pair"][0]*row["cos_lag"][0] < 0)

    def test_twist_sign_and_moments(self):
        # Directly check the determinant twist against both Poisson shifts.
        for h in (F(1, 13), F(-7, 123)):
            for d, r, a, b in ((-8, 9, 7, 1), (3, -4, -5, 7)):
                y, z = 17-h*a, 23-h*d
                self.assertEqual(-r*y+b*z+h*(d*b-r*a), -17*r+23*b)
        # D=x*d/dx preserves the plateau at zero. Its action on moment k
        # after integration by parts is multiplication by -(k+1).
        for k in [-1]+list(range(0, 16, 2)):
            weight = F(1)
            for j in range(8):
                weight *= 1-F(k+1, 2*j+1)
            self.assertEqual(weight, int(k == -1))
