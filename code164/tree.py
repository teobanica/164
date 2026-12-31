"""Check the CUDA census by exact integer reflection on the circle."""
import json
from pathlib import Path
from math import comb,gcd
from collections import Counter
fall=[[1]]
power=[[1]]
for n in range(1,9):
    a=fall[-1]
    fall.append([x-(n-1)*y for x,y in zip([0]+a,a+[0])])
    power.append([0]*(n+1))
    for j in range(n//2+1):
        power[n][n-2*j]=comb(n,j)*4**j
stats=Counter()
levels=[0]*9
def rec(b,m,c,f):
    i=len(b)
    levels[i-1]+=1
    mod=1<<(i-i.bit_count())
    p=sum(x*y for x,y in zip(b,power[i]))
    z=(-p-sum(x*y for x,y in zip(m,fall[i])))%mod
    h=sum(x*y for x,y in zip(c,f))
    a=sum(x*y for x,y in zip(c[:0:-1],f[1:]))
    q=(256>>i)
    v=q*f[0]
    t=a+v*z
    low=(-h-t)//(v*mod)+1
    top=(h-t-1)//(v*mod)
    if i==8:
        stats[max(0,top-low+1)]+=1
        return
    for j in range(low,top+1):
        w=z+j*mod
        g=t+j*v*mod
        f1=f+[0]
        new=[h*y-g*x for x,y in zip(reversed(f1),f1)]
        d=gcd(*new)
        rec(b+[w],m+[p+w],c+[q*w],[x//d for x in new])
rec([1],[1],[512],[1])
levels[-1]=sum(i*v for i,v in stats.items())
print("Depth zero through eight:",*levels)
print("Children at depth seven:",*[stats[i] for i in range(9)])
data=json.loads(Path(__file__).with_name('tree_cuda.json').read_text())
assert data['backend']=='cuda' and data['blocks']*data['threads']==2**26
assert [stats[i] for i in range(9)]==data['extension_counts']
assert sum(stats.values())==levels[7] and all(0<=i<=8 for i in stats)

# Round upwards at every multiplication to bound the infinite product.
def check_product(q,cap):
    scale=1<<180
    up=lambda a,b: (a+b-1)//b
    power=up(q**4*scale,(q+1)**4)
    prod=scale
    for j in range(16):
        prod=up(prod*(4*scale+power),4*scale)
        power=up(power**2,scale)
    assert power<scale and 100*prod < cap*(scale-power)
    print("Product upper millionths, q =",q,up(10**6*prod,scale-power))
check_product(4000,880)
check_product(2800,785)
assert 1000**2*(100+15*785)<8*998**2*1500
