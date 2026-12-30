import json
import os
from pathlib import Path
from random import Random
from shutil import which
import subprocess
from tempfile import TemporaryDirectory
from unittest import TestCase, skipUnless

import blocks
from cert import Logs, power_floor
from cube_sieve import DATA, HERE, SCALE, START, STOP, build, certify, constants, scan, verify


def known_candidates():
    return json.loads((DATA/"cube_sieve.jsonl").read_text(encoding="utf-8"))


class SnapshotTests(TestCase):
    def test_snapshot_and_independent_powers(self):
        data = known_candidates()
        self.assertEqual((data["first"], data["end_exclusive"], data["blocks"]),
                         (START**3, STOP**3, 3*(STOP-START)))
        self.assertEqual((len(data["kept"]), data["hits"]), (101, 20))
        ref = Logs(512)
        for r in data["kept"]:
            self.assertEqual(r, certify(r["k"], ref))
            self.assertEqual(power_floor(r["k"], r["m"], 220), r["k"]+r["offset"])
        prefix = blocks.scan(START**3-1)
        small = [(r["k"]+i*r["q"], r["m"]+i*r["p"])
                 for r in prefix["runs"] for i in range(r["count"])]
        self.assertEqual([k for k, m in small], [6, 10, 1542, 77075, 113939])
        actual = small + [(r["k"], r["m"]) for r in data["kept"] if not r["offset"]]
        old = json.loads((DATA/"blocks.jsonl").read_text(encoding="utf-8"))
        self.assertEqual(actual[:17], [(r["k"], r["m"]) for r in old["runs"]])
        windows = [json.loads(s) for s in (DATA/"isolation.jsonl").read_text().splitlines()]
        self.assertEqual(actual[3:], [(r["k"], r["m"]) for r in windows if r["k"] < STOP**3])
        self.assertEqual(len(actual), 25)
        self.assertEqual(verify(data), [k for k, m in actual])
        with self.assertRaises(ArithmeticError):
            verify(dict(data, parts=4, kept=data["kept"][:-1]))


@skipUnless(which(os.environ.get("CXX", "g++")), "C++17 compiler required")
class SieveTests(TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/"sieve"
        build(cls.exe, parallel=False)

    def test_subdivisions_and_large_exponents(self):
        for start, end in [(64, 2200), (2**30-5, 2**30)]:
            expected = blocks.scan(end**3-1, start**3)
            hits = [r["k"]+i*r["q"] for r in expected["runs"] for i in range(r["count"])]
            for parts in (3, 4):
                row = scan(self.exe, start, end, parts)
                self.assertEqual([r["k"] for r in row["kept"] if not r["offset"]], hits)
        for r in known_candidates()["kept"]:
            if r["offset"] or r["k"] < 10**18:
                continue
            t = blocks.cube_root(r["k"])
            self.assertIn(r, scan(self.exe, t, t+1, 4)["kept"])

    def test_first_cube_against_all_integers(self):
        ref = Logs(256)
        expected = []
        for k in range(64**3, 65**3):
            f = ref.two*k-ref.ln(k)
            m = (f*2+ref.ten).floor_ratio(ref.ten*2)
            d = f-ref.ten*m
            if (d*k-ref.ten).hi < 0 and (d*k+ref.ten).lo > 0:
                expected.append(k)
        row = scan(self.exe, 64, 65)
        self.assertTrue(set(expected) <= {r["k"] for r in row["kept"]})

    def test_fixed_point_and_convergents(self):
        # Compare C++ primitives against arbitrary-precision Python integers.
        src = r"""
#define main sieve_main
#include "cube_sieve.cpp"
#undef main
int main() {
    Table tab;
    for (int i=0; i<256; ++i) {
        U k=read_uint(), x=read_uint(), y=read_uint();
        Word cap=Word(read_uint());
        auto s=slope((tab.alpha-tab.c/k)>>1,cap);
        std::cout<<decimal(high(x,y))<<" "<<decimal(tab.phase(k))<<" "
                 <<s.q<<" "<<s.inverse<<"\n";
    }
}
"""
        exe = self.exe.with_name("probe")
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O2",
                        "-I", str(HERE), "-x", "c++", "-", "-o", str(exe)],
                       input=src, text=True, check=True)
        rng = Random(173)
        values = list(constants())
        alpha, _, c = values[:3]
        cases = []
        for i in range(256):
            k = ((256+i) << 81) + (rng.randrange(1 << 81) if i % 2 else 0)
            if i < 72:
                k = 1 << (18+i)
            x, y = (SCALE-1, SCALE-1) if i == 0 else (rng.getrandbits(128), rng.getrandbits(128))
            cap = 2*blocks.cube_root(k)**2
            values.extend((k, x, y, cap))
            cases.append((k, x, y, cap))
        out = subprocess.run([str(exe)], input=" ".join(map(str, values)), text=True,
                             stdout=subprocess.PIPE, check=True)
        self.assertEqual(len(out.stdout.splitlines()), len(cases))
        l = Logs(384)
        for (k, x, y, cap), line in zip(cases, out.stdout.splitlines()):
            high, phase, q, inv = map(int, line.split())
            self.assertEqual(high, x*y//SCALE)
            p, den = blocks.slope((alpha-c//k)//2, SCALE//2, cap)
            self.assertEqual((q, p*inv % q), (den, 1))
            f = l.two*k-l.ln(k)
            ref = (f*SCALE).floor_ratio(l.ten)
            self.assertLessEqual(min((phase-ref) % SCALE, (ref-phase) % SCALE), 2**28)
