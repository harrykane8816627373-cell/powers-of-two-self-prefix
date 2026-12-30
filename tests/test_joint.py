import json
import unittest
from fractions import Fraction as F
from itertools import combinations, product

from cert import Logs
from joint import alpha_digits, energy, exact, known_energy, parents, prefix_family, slots
from study import DATA


def explicit_integral(indices):
    """Add on finest half-open cells, without ancestry counts."""
    top = max(n.bit_length()-1 for n in indices)
    x = y = 0
    for i in range(1 << top):
        u = v = 0
        for n in indices:
            j = n.bit_length()-1
            if n << (top-j) <= (1 << top)+i < (n+1) << (top-j):
                if j % 2:
                    v -= 1 << (j//2)
                else:
                    u += 1 << (j//2)
        x += u*u+2*v*v
        y += 2*u*v
    return F(x, 1 << top), F(y, 1 << top)


class JointTests(unittest.TestCase):
    def test_integral(self):
        for subset in combinations([2, 4, 5, 7, 10, 16, 19, 21, 28, 38], 4):
            row = energy(subset)
            self.assertEqual((F(*row["rational"]), F(*row["sqrt2"])),
                             explicit_integral(subset))
        self.assertEqual(energy([])["rational"], [0, 1])
        self.assertEqual(known_energy()["pairs"], [(r, 1) for r in (8,14,28,39,47)])

    def test_path_relation(self):
        zeros = []
        for ell in range(2, 11):
            for i in range(1, ell):
                a, A = 2**i, 2**ell
                for B in range(A):
                    b = B >> (ell-i)
                    if (A-1)*(b-i) == (a-1)*(B-ell):
                        zeros.append((i, ell, b, B))
        self.assertEqual(zeros, [(1, 2, 1, 2)])

    def test_no_missing_parent_candidate(self):
        self.assertEqual(len(list(slots())), 5)
        for n in range(6, 60):
            for b in (0,1):
                for i in range(20):
                    for j in range(20):
                        D = (n+F(i,20))**2/(n+(b+F(j,20))/2)
                        self.assertGreater(D,n-1)
                        self.assertLess(D,n+3-b)
        # Real normalized mantissas can require b=0, s=2.
        # These are a boundary test, not an actual power of two.
        D, n, u = 20, 18, F(999,1000)
        self.assertTrue(2*n <= 2*(n+u)**2/D < 2*n+1)

    def test_zero_difference_gap(self):
        for r in range(1, 11):
            a = 1 << r
            for b in range(a):
                self.assertGreaterEqual(F(b,a)-F(b-r,a-1), F(1,a))
            for h in range(1, 4):
                M = 10**h
                matching = [b for b in range(a) if (M-1)*(b-r) % (a-1) == 0]
                self.assertLessEqual(len(matching), 2*M)

    def test_rational_centers(self):
        for r in range(1, 14):
            a = 2**r
            allowed = [b for b in range(a) if (b-r) % (a-1) == 0]
            self.assertEqual(allowed, [0, 1] if r == 1 else [r])
            for b in allowed:
                tau = F(b-r, a-1)
                self.assertLessEqual(tau, 0)
                self.assertEqual(a*tau-b, tau-r)
                self.assertLessEqual(a*tau-b, -1)

    def test_capped_negative_loss(self):
        for values in product((-7,-2,-1,0,1,3,11), repeat=5):
            p = [x for x in values if x > 0]
            v = [-x for x in values if x < 0]
            individual = sum(x*x for x in p)
            joint = max(0,sum(values))**2
            bound = sum(min(x*x, 2*x*y) for x in p for y in v)
            self.assertGreaterEqual(joint, individual-bound)
            self.assertLessEqual(joint, sum(p)**2)

    def test_labels_with_either_sign(self):
        N = 2**90
        for k in [N-1, N, N+1, 2*N-1, 2*N]:
            for sign in [-1, 1]:
                value = F(sign, 10**20)
                eta = F(1, 10**22)
                err = eta/(10*N)
                for e, h in product([-err, 0, err], repeat=2):
                    T, M = value+e, k*value/N+h
                    self.assertGreater(abs(T), eta)
                    self.assertEqual(round(N*M/T), k)

    def test_triple_window(self):
        for T in [10, 100, 1000]:
            for i in range(1, 102):
                y = T-F(i,100)
                result = (T-1 <= y < T and 2*T-1 <= 2*y*y/T < 2*T
                          and 4*T-2 <= 4*y**4/T**3 < 4*T-1)
                self.assertEqual(result, 1-F(1,2*T) <= (y/T)**4 < 1-F(1,4*T))

    def test_interval_log_and_direct_power(self):
        logs = Logs(256)
        for n in range(2, 2000):
            self.assertEqual(exact(logs,n), str(2**n).startswith(str(n)))

    def test_digits_and_small_scan(self):
        self.assertEqual(alpha_digits(20), "30102999566398119521")
        self.assertEqual(alpha_digits(1270)[:115], alpha_digits(115))
        stored = json.loads((DATA/"joint.jsonl").read_text(encoding="utf-8").splitlines()[0])
        self.assertTrue(all(not v["early_pairs"] and not v["unresolved"]
                            and v["minimum"] > stored["limit"] for v in stored["cases"]))
        small = parents(60)
        for key in ["width","limit","first_alpha"]:
            self.assertEqual(small[key], stored[key])
        for a, b in zip(small["cases"], stored["cases"]):
            self.assertGreaterEqual(a["minimum"], b["minimum"])
        # A deliberately weak filter must leave undecided cases visible.
        self.assertTrue(any(v["unresolved"] for v in parents(200, 2, 2)["cases"]))

    def test_prefix_families(self):
        logs = Logs(384)
        p,q = list(logs.lowers(4))[-1]
        starts = set()
        for h in range(1, 16):
            row = prefix_family(logs, p, q, h)
            starts.add(row["s"])
            n = 10**row["d"]+row["s"]
            branch = [2**i*n+i for i in range(4)]
            self.assertEqual(branch[1]//2, branch[0])
            self.assertEqual(branch[2]//2, branch[1])
            self.assertNotEqual(branch[3]//2, branch[2])
            self.assertTrue(all(row["prefix"] >= 1 for row in row["first_three"]))
        self.assertEqual(len(starts), 15)
        for extra in range(3):
            family = prefix_family(logs, p, q, 1, extra)
            self.assertEqual(family["d"], len(str(q*q-1))+extra)
        with self.assertRaises(ValueError):
            prefix_family(logs, p, q, q)


if __name__ == "__main__":
    unittest.main()
