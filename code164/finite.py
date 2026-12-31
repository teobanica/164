"""Finite norm-one path on [-4,4], with integer bounds on all errors."""
def path(limit):
    D = 1 << 192
    mask = (1 << limit)-1
    q, b, C, F, H, E = [1], [1], [D], [D], D, 0
    worst, err, mass = D*D, 0, 0
    for n in range(1,limit+1):
        # Expand (x)_n in the monic Chebyshev basis, P_0=1.
        h = n-1
        ext = q+[0,0]
        q = [((8*ext[1])-h*q[0]) & mask]+[
            (q[i-1]+4*ext[i+1]-h*ext[i]) & mask for i in range(1,n+1)]
        assert q[n] == 1
        modulus = 1 << (n-n.bit_count())
        residue = -sum(u*v for u,v in zip(q,b)) % modulus
        pred = -sum(x*y for x,y in zip(F[1:],C[:0:-1]))
        r = (pred << (n+1)) - residue*D*D
        val = residue + modulus*((2*r+modulus*D*D)//(2*modulus*D*D))
        b.append(val)
        assert (val-residue) % modulus == 0
        C.append((val*D) >> (n+1))
        assert abs(val) <= 1 << (n+1)
        G = (C[n]*D-pred)//H
        assert abs(G) < D
        F = [D]+[F[i]-(G*F[n-i]//D) for i in range(1,n)]+[-G]
        size = sum(map(abs,F))
        # Residuals at 1<=j<n by reversal; at j=n directly.
        E = max(E+(abs(G)*E+D-1)//D + n*D,
                abs(sum(x*y for x,y in zip(F,reversed(C))))+size)
        h0 = sum(x*y for x,y in zip(F,C))
        H = h0//D
        assert h0-size > D*D//2 and size < 100*D
        assert 100*E*(limit+1) < D*D//4
        worst, err, mass = min(worst,h0-size), max(err,E), max(mass,size)
        if n <= 16:
            from math import comb
            raw = sum(comb(n,j)*4**j*b[n-2*j] for j in range(n//2+1))
            print(n, raw)
        if n&(n+1)==0 and n>16:
            print('Through',n,'lower diagonal per mille',1000*worst//(D*D),
                  'max row sum ceiling',(mass+D-1)//D,'error bits',384-err.bit_length())
    return b

if __name__ == '__main__':
    path(2047)

def grid_check():
    """Use differences of polynomial values for the binary block matrices."""
    from math import comb
    checks=0
    for n in (32,64,96,128,160,192,256):
        pts=list(range(n+1))
        a,b=[2]*(n+1),pts[:]
        for _ in range(2,n+1):
            a,b=b,[x*v-4*u for x,v,u in zip(pts,b,a)]
        for t in range(6):
            diff=[x**t*y for x,y in zip(pts,b)]
            for k in range(1,n):
                diff=[v-u for u,v in zip(diff,diff[1:])]
                j=n-k
                if j<=20:
                    # Odd part of k! disappears modulo two.
                    power=k-n.bit_count()-t.bit_count()
                    assert diff[0]%(1<<power)==0
                    assert ((diff[0]>>power)&1)==comb(j+2*t,t)%2
                    checks+=1
    print("Binary column checks:",checks)

if __name__ == '__main__':
    grid_check()
