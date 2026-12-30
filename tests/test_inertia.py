import json
from itertools import product
from unittest import TestCase

from inertia_check import DATA, central, check_layer, slot


class InertiaTests(TestCase):
    def test_central_coefficients(self):
        for n in range(2, 11):
            v = [1]
            for j in range(1, 9):
                for _ in range(2):
                    w = [0]*(len(v)+n-1)
                    for i, t in enumerate(v):
                        for r in range(n):
                            w[i+r] += t
                    v = w
                k = j*(n-1)
                self.assertEqual(central(n, j), (v[k], v[k-1]))

    def test_small_certificates(self):
        data = list(map(json.loads, (DATA/"inertia.jsonl").read_text().splitlines()))
        for e in (10, 11):
            self.assertEqual(check_layer(e), data[e-10])
        self.assertEqual([d["eigenvalues_above"] for d in data], [1, 0, 2, 1])
        self.assertNotEqual(slot(65536, 77075), slot(65536, 113939))

    def test_walsh_and_fourth_moment(self):
        # Synthetic signed frequency weights and an omitted vector.
        n = 8
        labels = list(range(5, 11))
        a = [(j*j-7, 2*j-11, j-4) for j in labels]
        y = (51, -47, 39)
        def form(x, z):
            return sum(w*b*c for w, b, c in zip((3, -5, 2), x, z))

        def evaluate(signs, omit):
            x = [sum(s*v[i] for s, v in zip(signs, a))-omit*y[i] for i in range(3)]
            return form(x, x)

        walsh = [[(-1)**((u & j).bit_count()) for j in labels] for u in range(2*n)]
        p = sum(form(v, v) for v in a)
        self.assertEqual(sum(evaluate(s, 1) for s in walsh), len(walsh)*(p+form(y, y)))
        second = p*p+4*sum(form(v, z)**2 for i, v in enumerate(a) for z in a[:i])
        self.assertEqual(sum(evaluate(s, 0)**2 for s in product((-1, 1), repeat=len(a))),
                         (1 << len(a))*second)

    def test_local_determinants(self):
        # Clear the factors of N by using columns (N, n) instead of (1, n/N).
        n = 64
        for size in (1, 2, 5):
            for weights in product((-2, 0, 1), repeat=size):
                x = range(n+1, n+size+1)
                a, b, d = (sum(w*n**(2-j)*k**j for w, k in zip(weights, x))
                           for j in range(3))
                det = sum(weights[i]*weights[l]*(x[i]-x[l])**2*n*n
                          for i in range(size) for l in range(i))
                self.assertEqual(a*d-b*b, det)
                if size <= 2:
                    self.assertEqual(a+d > 0 or det < 0, max(weights) > 0)
                if max(weights) <= 0:
                    self.assertTrue(a+d <= 0 and det >= 0)
