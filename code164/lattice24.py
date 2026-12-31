"""Check finite instances of the two-sided binary column identity and the inversion step."""
from math import comb

def rank_two(columns):
    basis = {}
    for v in columns:
        while v:
            i=v.bit_length()-1
            if i not in basis:
                basis[i]=v
                break
            v ^= basis[i]
    return len(basis)

def parities(n,d,lag):
    # The odd part of k! does not change the parity after scaling.
    def P_value(x):
        a,b=2,x
        for _ in range(1,n):
            a,b=b,x*b-4*a
        return b
    row=[P_value(x) for x in range(n+d)]
    cols=[0]*(lag+d)
    for t in range(d):
        diff=row
        for k in range(1,n+d):
            diff=[v-u for u,v in zip(diff,diff[1:])]
            j=n-k
            if j>lag:
                continue
            bit=0 if t+j<0 else comb(j+2*t,t)&1
            power=k-n.bit_count()-t.bit_count()
            assert power>=0 and diff[0] % (2<<power) == (bit<<power)
            cols[j+d-1] |= bit<<t
        row=[i*y for i,y in enumerate(row)]
    for j in range(lag+1):
        assert rank_two(cols[j:j+d])==d
    return d*(lag+d),lag+1

def inverse(d):
    # Binomial rows convert R_{N+k} to H(X^i).
    # The first-kind recurrence returns R_{N+t}+R_{N-t}.
    a,b=[2],[0,1]
    for t in range(1,d+1):
        test_row=[0]*(2*t+1)
        for i,z in enumerate(b):
            for j in range(i+1):
                test_row[t+i-2*j]+=z*comb(i,j)
        assert test_row==[1]+[0]*(2*t-1)+[1]
        a,b=b,[x-y for x,y in zip([0]+b,a+[0,0])]

if __name__=='__main__':
    count=blocks=0
    for n,d,lag in ((64,8,32),(96,6,19),(128,15,64),(192,9,40),(256,20,90)):
        x,y=parities(n,d,lag)
        count+=x
        blocks+=y
    inverse(100)
    print("Two-sided column entries:",count)
    print("Invertible consecutive blocks:",blocks)
    print("Chebyshev inversion identities:",100)
