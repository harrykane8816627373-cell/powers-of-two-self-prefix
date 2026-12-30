// Integer-only candidate filter. See research/2026-12-30-cube-sieve.md.
// Run through cube_sieve.py, which supplies certified fixed-point constants.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = unsigned __int128;
using Word = std::uint64_t;
constexpr U HALF = U(1) << 127;  // half of the fractional modulus 2^128
constexpr U ERROR = U(1) << 28; // 2^-100 in these units

U read_uint() {
    std::string s;
    if (!(std::cin >> s)) throw std::runtime_error("missing integer");
    U v = 0;
    for (char c : s) {
        if (c < '0' || c > '9' || v > (~U(0) - (c-'0')) / 10)
            throw std::runtime_error("bad unsigned integer");
        v = 10*v + (c-'0');
    }
    return v;
}

std::string decimal(U v) {
    std::string s;
    do { s += char('0' + v%10); v /= 10; } while (v);
    return std::string(s.rbegin(), s.rend());
}

// High 128 bits of the exact 256-bit product.
inline U high(U a, U b) {
    Word x = a, y = a >> 64, z = b, w = b >> 64;
    U u = U(y)*z + ((U(x)*z) >> 64);
    U v = U(x)*w + Word(u);
    return U(y)*w + (u >> 64) + (v >> 64);
}

struct Table {
    U alpha, tail, c;
    U base[256], inverse[256], coeff[16];
    Table() {
        alpha = read_uint();
        tail = read_uint();
        c = read_uint();
        for (int i=0; i<256; ++i) {
            base[i] = read_uint();
            inverse[i] = read_uint();
        }
        for (int i=1; i<=15; ++i) coeff[i] = read_uint();
    }

    // Fractional part of k*log10(2) - log10(k), up to circular error 2^-100.
    U phase(U k) const {
        int e = k >> 64 ? 127-__builtin_clzll(Word(k >> 64))
                        : 63-__builtin_clzll(Word(k));
        U frac = k << (128-e);  // discard the leading one (k >= 64^3)
        int i = frac >> 120;
        U rem = frac - (U(i) << 120);
        U z = i ? high(rem, inverse[i]) : rem;
        U p = coeff[15];
        for (int j=14; j; --j) p = coeff[j] - high(z, p);
        return (k-e)*alpha + high(k-e, tail) - base[i] - high(z, p);
    }
};

struct Slope { Word q, inverse; };

// Convergents of the approximate derivative. The previous denominator
// supplies p^{-1} with alternating sign; no numerator is needed.
Slope slope(U num, Word cap) {
    U den = HALF;
    Word b = 1, q = 0;
    bool positive = false;
    while (den) {
        U v = num/den;
        if (q && v > cap) break;
        U next = v*q+b;
        if (next > cap) break;
        b = q;
        q = Word(next);
        U r = num-v*den;
        num = den;
        den = r;
        positive = !positive;
    }
    // [0] has previous denominator 0. [0;a] has p=1, previous q=1.
    return {q, positive ? q-b : b};
}

struct Stats {
    Word blocks = 0, lines = 0;
    U points = 0;
    std::vector<U> kept;
};

void block(const Table& tab, U a, U end, Word t, Stats& out) {
    U m = (a+end-1)/2;
    Word cap = 2*t*t;
    U derivative = tab.alpha - tab.c/m;
    Slope s = slope(derivative >> 1, cap);
    ++out.blocks;
    U mid = tab.phase(m);
    U frac = mid*s.q;
    constexpr U radius = U(7) << 124;
    if (std::min(frac, -frac) > radius) return;
    Word rounded = Word(high(mid, s.q)) + (frac >= HALF);
    Word shift = (U(rounded)*s.inverse) % s.q;
    Word offset = (m-a+s.q-shift) % s.q;
    U k = a+offset;
    if (k >= end) return;
    ++out.lines;
    U bound = (~U(0))/a + 1 + ERROR;
    // First-order test on the progression, with room for curvature.
    U coarse = (HALF >> 2)/(t*t) + 1;
    for (; k<end; k+=s.q) {
        ++out.points;
        U linear = mid + (k-m)*derivative;
        if (std::min(linear, -linear) > coarse) continue;
        U r = tab.phase(k);
        if (std::min(r, -r) <= bound) out.kept.push_back(k);
    }
}

int main() try {
    U lo = read_uint(), hi = read_uint(), parts = read_uint();
    if (lo < 64 || lo >= hi || hi > (U(1)<<30) || (parts!=3 && parts!=4))
        throw std::runtime_error("bad cube range or subdivision");
    Table tab;
    int first = int(lo), last = int(hi), n = int(parts);
    constexpr int chunk = 32768;
    int count = (last-first+chunk-1)/chunk;
    std::vector<Stats> stats(count);
    #pragma omp parallel for schedule(dynamic)
    for (int j=0; j<count; ++j) {
        int start = first+j*chunk;
        for (Word t=start; t<Word(std::min(last, start+chunk)); ++t) {
            U a = U(t)*t*t;
            Word size = 3*t*t+3*t+1;
            for (int i=0; i<n; ++i)
                block(tab, a+size*i/n, a+size*(i+1)/n, t, stats[j]);
        }
    }
    U blocks=0, lines=0, points=0;
    for (const Stats& s : stats) {
        blocks += s.blocks;
        lines += s.lines;
        points += s.points;
        for (U k : s.kept) std::cout << decimal(k) << '\n';
    }
    std::cout << decimal(blocks) << " " << decimal(lines) << " "
              << decimal(points) << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
