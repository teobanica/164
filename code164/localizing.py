"""Count strict paths using the two localizing determinants in ordinary moments."""
from collections import Counter


def det(M):
    # Fraction-free elimination, with nonzero leading minors as pivots.
    a = [list(row) for row in M]
    if not a:
        return 1
    prev = 1
    for i in range(len(a)-1):
        p = a[i][i]
        assert p != 0
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                a[j][k] = (p*a[j][k]-a[j][i]*a[i][k])//prev
        prev = p
    return a[-1][-1]


def interval_tree():
    # Directly in ordinary integer moments, using the two localizing forms.
    # Appending m_n changes the last diagonal element of each form affinely.
    # Their leading proper minors are positive by strictness of the previous prefix.
    fall = [[1]]
    for n in range(1,9):
        old = fall[-1]
        fall.append([a-(n-1)*b for a,b in zip([0]+old,old+[0])])
    hist = Counter()
    levels = [0]*9
    def visit(m):
        n = len(m)
        levels[n-1] += 1
        mod = 1 << (n-n.bit_count())
        r = -sum(a*b for a,b in zip(fall[n],m)) % mod
        x = m+[0]
        if n%2:
            plus = [4*a+b for a,b in zip(x,x[1:])]
            minus = [4*a-b for a,b in zip(x,x[1:])]
        else:
            plus = x
            minus = [16*a-b for a,b in zip(x,x[2:])]
        def bound(z):
            d = (len(z)+1)//2
            A = [z[i:i+d] for i in range(d)]
            c = det([row[:-1] for row in A[:-1]])
            assert c>0
            return (-det(A))//c + 1
        lo,hi = bound(plus), -bound(minus)
        moves = range(lo+(r-lo)%mod,hi+1,mod)
        if n==8:
            hist[len(moves)] += 1
            levels[8] += len(moves)
        else:
            for v in moves:
                visit(m+[v])
    visit([1])
    counts = [hist[i] for i in range(9)]
    assert levels==[1,7,37,343,1213,8491,50427,555005,1409050]
    assert counts==[56470,120337,118497,102308,78387,49458,23201,6025,322]
    print("VII. Strict vertices at depths 0 to 8",levels)
    print("VII. Children at depth 7",counts)


if __name__ == "__main__":
    interval_tree()
