import json
from unittest import TestCase

from cert import Unresolved
from dual_bounds import ONE, ZERO
from residual_bands import coefficient, fourier_matrix, matrix, phases, weight
from study import DATA


class BandTests(TestCase):
    def test_coefficients(self):
        for L in range(2, 26):
            # Independent convolution of two triangular arrays.
            def triangle(j):
                return max(0, L-abs(j))
            for j in range(-2*L, 2*L+1):
                terms = sum(triangle(a)*triangle(j-a) for a in range(1-L, L))
                correction = triangle(j-L)+triangle(j+L)-2*triangle(j)
                self.assertEqual(coefficient(L, j), 4*terms+L**2*correction)
            self.assertEqual(3*coefficient(L, 0), 2*L**3+4*L)
            self.assertEqual(sum(coefficient(L, j) for j in range(1-2*L, 2*L)),
                             4*L**4)

    def test_two_bands(self):
        with self.assertRaises(Unresolved):
            weight(17, ZERO)
        for L in (3, 7, 19):
            points = [ONE*j/101 for j in (1, 7, 20, 50, 93)]
            for a, b in zip(matrix(points, L), fourier_matrix(points, L), strict=True):
                self.assertLessEqual(max(a.lo, b.lo), min(a.hi, b.hi))

    def test_determinant_detects_direction(self):
        data = json.loads((DATA/"residual_bands.jsonl").read_text(encoding="utf-8"))
        angles, values = phases(22, 512, 64)
        self.assertEqual((angles, len(values)), (144, 56))
        self.assertEqual((data["angles"], data["selected"]), (angles, len(values)))
        for row in data["rows"]:
            L = row["L"]
            diag, re, im = matrix(values, L)
            det = diag**2-re**2-im**2
            self.assertEqual((diag*L**2).packed(32), row["diag"])
            self.assertEqual((det*L**4).packed(32), row["det"])
            if L == 13:
                self.assertLess(diag.hi, 0)
                self.assertLess(det.hi, 0)
                self.assertTrue(row["positive_direction"])
            if L == 32*(1 << 22):
                self.assertLess(diag.hi, 0)
                self.assertGreater(det.lo, 0)
                self.assertFalse(row["positive_direction"])
                self.assertEqual(row["positive_weights"], 0)
