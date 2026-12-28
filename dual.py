"""Two disjoint stationary branches, signed physical sum, and finite remainder."""
import argparse
from math import gcd
from cert import Scale, Unresolved
from dual_bounds import (Ball, ONE, ZERO, S, LOGS, LN10, LN2, PI, turns, log_ratio)
from phase import INTEGRAL, RADIUS
from study import DATA, serialize

BETA = 3*ONE/2
A = 9*ONE/10
MID = A/2
OUTPUT_BITS = 56
CUTOFF = 2048


def window(u):
    """The same scale window as phase.py, without any floating point."""
    x = (u-5*ONE/2)*100/49
    t = ONE-x**2
    return u*Ball(max(0,t.lo),max(0,t.hi))**8


def spectral(t):
    """Real envelope H(t) of W-hat(t) = e(-.45 t) H(t), t >= 0."""
    if t.lo >= BETA.hi:
        return ZERO
    if t.lo < 0 or t.hi >= BETA.lo:
        raise Unresolved("frequency at a spline boundary")
    x = t*2/3

    def poly(coeffs):
        y = ZERO
        for a in coeffs:
            y = y*x+a
        return y

    corr = 512*(1-x)**7*poly([5,35,101,147,101,35,5])/5005
    curv = 4096*(1-x)**5*poly([10,50,95,75,7,-5,-1])/1155
    return MID**2*corr + curv/(4*PI**2)


def bump_transform(d):
    """Inverse transform of (1-(4s/3)^2)^3 on [-3/4,3/4]."""
    v = d*PI*3/2
    if max(abs(v.lo), abs(v.hi)) <= S:
        # 3/4 * integral x^(2j) (1-x^2)^3 dx over [-1,1].
        term = ONE*24/35
        total = term
        for j in range(24):
            term = -term*v**2/((2*j+2)*(2*j+9))
            total = total + term
        # Taylor remainder <= 1/50! < 1/S.
        return total + Ball(-1,1)
    if v.hi < 0:
        v,d = -v,-d
    if v.lo <= 0:
        raise Unresolved("trigonometric argument too wide")
    cs,sn = turns(d*3/4)
    return 72*((v**3-15*v)*cs + (15-6*v**2)*sn)/(v**7)


def physical_w(z):
    d = z-MID
    return (MID**2-d**2)*bump_transform(d)**2


def X(s):
    return (s.q*ONE)/Ball(s.L.lo,s.L.hi)


def physical(s):
    """T_X, summing the nearest m and enclosing every omitted signed term."""
    x = X(s)
    first,last = (x*2).floor()+1, (x*3).floor()
    if first < 10:
        raise ValueError("outside tail bound")
    total,omitted = ZERO,0
    rate = Ball(s.L.lo,s.L.hi)/s.q
    for k in range(first,last+1):
        v = window(rate*k)
        if v.hi == 0:
            continue
        l = LOGS.ln(k)
        raw = LN2*k-Ball(l.lo,l.hi)
        m = (raw/LN10+ONE/2).floor()
        z = (raw-LN10*m)*k
        d = z-MID
        if d.lo >= CUTOFF*S or d.hi <= -CUTOFF*S:
            omitted += 1
        else:
            total = total + v*physical_w(z)
    # Each omitted W <= 0. V <= 3. The non-nearest m have |d| >= j*k.
    tail = ONE*(3*omitted)/CUTOFF**6 + ONE*(9*(last-first+1))/first**6
    return total + Ball(-tail.hi,0)


def branches(s):
    """Test both integer choices, returning ell, nu, branch and sigma in the window."""
    q = s.q
    top = (3*BETA*LN10*X(s)).floor()
    for ell in range(1,top+1):
        nu0 = (ell*LN2.lo)//LN10.hi
        if nu0 != (ell*LN2.hi)//LN10.lo:
            raise Unresolved("ambiguous alias")
        a,b = ell*LN2.lo-nu0*LN10.hi,ell*LN2.hi-nu0*LN10.lo
        if a <= 0:
            raise Unresolved("frequency not strictly positive")
        u,v = ell*s.L.lo,ell*s.L.hi
        found = False
        for branch in (0,1):
            lo,hi = a+branch*LN10.lo,b+branch*LN10.hi
            if 2*lo >= 3*LN10.hi or v <= 2*q*lo or u >= 3*q*hi:
                continue
            if 2*hi >= 3*LN10.lo or u <= 2*q*hi or v >= 3*q*lo:
                raise Unresolved("support boundary")
            if found:
                raise AssertionError("stationary branches overlap")
            found = True
            yield ell,nu0-branch,branch,Ball(lo,hi)


def stationary(s):
    totals = [ZERO,ZERO]
    sizes = [0,0]
    primitive = [ZERO,ZERO]
    energy = [ZERO,ZERO]
    primitive_energy = [ZERO,ZERO]
    primitive_sizes = [0,0]
    rate = Ball(s.L.lo,s.L.hi)/s.q
    for ell,nu,j,sigma in branches(s):
        sizes[j] += 1
        is_primitive = gcd(ell,nu) == 1
        primitive_sizes[j] += int(is_primitive)
        v = rate*ell/sigma
        win = window(v)
        if win.hi == 0:
            continue
        delta = sigma/LN10
        theta = (1-log_ratio(ell,sigma))*ell/LN10 + ONE/8 - MID*delta
        cs,_ = turns(theta)
        amplitude = win*spectral(delta)/(LN10*ell).sqrt()
        term = 2*cs*amplitude
        totals[j] = totals[j]+term
        energy[j] = energy[j]+amplitude**2
        if is_primitive:
            primitive[j] = primitive[j]+term
            primitive_energy[j] = primitive_energy[j]+amplitude**2
    return sizes,totals,primitive_sizes,primitive,energy,primitive_energy


def experiment(p,q):
    s = Scale(LOGS,p,q)
    phys = physical(s)
    factor = RADIUS*INTEGRAL
    main = spectral(ZERO)*factor.numerator/factor.denominator/LN10
    sizes,terms,counts,primitive,energy,prim_energy = stationary(s)
    pred = main+terms[0]+terms[1]

    def pack(b):
        return b.packed(OUTPUT_BITS)

    return dict(p=p,q=q,floor_X=s.x,max_ell=(3*BETA*LN10*X(s)).floor(),
                counts=sizes,primitive_counts=counts,bits=OUTPUT_BITS,main=pack(main),
                primitive_twice_real=[pack(b) for b in primitive],
                energy=[pack(b) for b in energy],
                primitive_energy=[pack(b) for b in prim_energy],
                twice_real=[pack(b) for b in terms],prediction=pack(pred),
                physical=pack(phys),remainder=pack(phys-pred))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count",type=int,choices=[1,2],default=2)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--write",action="store_true")
    group.add_argument("--check",action="store_true")
    args = parser.parse_args()
    if args.count != 2 and args.write:
        parser.error("write only the full default experiment")
    path = DATA/"dual.jsonl"
    rows = []
    for p,q in LOGS.lowers(args.count):
        row = experiment(p,q)
        rows.append(row)
        print(serialize([row]),end="",flush=True)
    if args.write:
        path.write_text(serialize(rows),encoding="utf-8",newline="\n")
    if args.check:
        if serialize(rows).splitlines() != path.read_text().splitlines()[:args.count]:
            raise SystemExit("snapshot differs")


if __name__ == "__main__":
    main()
