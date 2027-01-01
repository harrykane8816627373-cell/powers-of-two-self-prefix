import unittest
from fractions import Fraction
from math import gcd

from cert import Logs, Scale, Unresolved
from prefix_coset import construct, rows, simplest, suffix


class CosetTests(unittest.TestCase):
    def test_open_fractions(self):
        for t in range(1, 24):
            for n in range(2*t):
                for step in (1, 2, 3):
                    lo = Fraction(n, t)
                    hi = Fraction(n+step, t)
                    x = simplest(lo, hi)
                    self.assertLess(lo, x)
                    self.assertLess(x, hi)
                    for q in range(1, x.denominator):
                        self.assertGreaterEqual((n*q//t + 1)*t, (n+step)*q)
        self.assertEqual(simplest(0, 1), Fraction(1, 2))
        with self.assertRaises(ValueError):
            simplest(1, 1)

    def test_exact_small_powers(self):
        for d in (4, 5):
            r = construct(d)
            scale = Scale(Logs(), r["p"], r["q"])
            self.assertEqual((r["floor_X"], r["h"]), (scale.x, scale.h0()))
            for z in r["candidates"]:
                k, m = z["k"], z["m"]
                y = (1 << k)//10**m
                self.assertEqual(y, z["floor_Y"])
                self.assertEqual(z["common"], max(i for i in range(d+1)
                                 if str(k)[:i] == str(y)[:i]))

    def test_both_cosets_and_carry(self):
        nonreduced = False
        carry = False
        for r in rows():
            M, a = suffix(r["trailing"])
            D, b = suffix(r["m_trailing"])
            q, p, B = r["q"], r["p"], r["B"]
            self.assertEqual(gcd(q//M, p//D), 1)
            nonreduced |= gcd(q, p) > 1
            self.assertLess((B//10)**2, 64*q*M*D)
            self.assertLessEqual(64*q*M*D, B*B)
            z = r["candidates"]
            self.assertEqual([t["floor_Y"] >= t["k"] for t in z],
                             [True, False, False, True])
            for i in (0, 2):
                self.assertEqual(z[i+1]["k"]-z[i]["k"], q)
                self.assertEqual(z[i+1]["m"]-z[i]["m"], p)
                bound = 1+sum(abs(t["k"]-t["floor_Y"]) for t in z[i:i+2])
                self.assertLess(2*bound, B)
            for t in z:
                k, m = t["k"], t["m"]
                self.assertTrue(str(k).startswith(r["leading"]))
                self.assertEqual((k % M, m % D), (a, b))
                self.assertEqual(q*(m-b)-p*(k-a), M*D*r["h"])
            good = [t["k"]//B == t["floor_Y"]//B for t in z]
            self.assertTrue(any(good))
            carry |= not all(good)
        self.assertTrue(nonreduced)
        self.assertTrue(carry)

    def test_invalid_or_short_blocks(self):
        for bad in ("0", "03", "x", "", "1234"):
            with self.assertRaises(ValueError):
                construct(4, bad)
        with self.assertRaises(ValueError):
            construct(6, "1", "-1")
        with self.assertRaises(Unresolved):
            construct(6, "12345", "0000")
