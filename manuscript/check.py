"""Exact polynomial checks for Bilgici's theta question. Run with python3 check.py."""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter
def poly(ts):
    c=Counter()
    for m,v in ts:c[tuple(sorted(m))]+=v
    return {m:v%19 for m,v in c.items() if v%19}
def mul(p,q):return poly((m+n,u*v) for m,u in p.items() for n,v in q.items())
def norm(m,v):
    r=[x%19 for x in m]
    return tuple(min(x,19-x) for x in r),0 if 0 in r else (-1)**(sum(x//19 for x in m)%2)*v
def T(m,v=1):return norm([2*x for x in m],v*(-1)**(sum(m)+len(m)))
def orbit(p,l=4):
    def terms():
        for m,v in p.items():
            for j in range(9):
                yield m,v
                m,v=T(m,v*pow(l,-1,19))
    return poly(terms())
def theta(a,b,c,d):
    return poly(norm((a+x,a-x,y+z,y-z),s) for x,y,z,s in [(d,b,c,1),(c,b,d,-1),(b,c,d,1)])
def sq(m):return sum(i*i for i in m)%19
def digits(m):return ''.join(map(str,m))
def word(s):return tuple(map(int,str(s)))
def reps(n):
    pool={m for m in combinations_with_replacement(range(1,10),n) if not sq(m)}
    out=[]
    while pool:
        m=min(pool)
        out.append(m)
        pool-=orbit({m:1}).keys()
    return out
C={(i,):(-1)**i*2*i%19 for i in range(1,10)}
B=poly(norm((a,b,a+b,b-a),-3*(-1)**(a+b)*a*b*(b*b-a*a)) for a,b in combinations(range(1,10),2))
S={word(178):1,word(235):-1,word(469):1}
def comp(p):return {m:v for m,v in p.items() if sq(m)==0}
C3=mul(C,mul(C,C))
F=comp(mul(B,C3))
G=comp(mul(C,C3))
Q=orbit({word(1239):6,word(1157):14})

rows = [
    ('0124', 567, 3), ('0124', 259, 6), ('0125', 127, 2),
    ('0126', 117, 18), ('0135', 249, 15), ('0135', 226, 1),
    ('0234', 449, 11), ('0245', 148, 17), ('0345', 679, 4),
    ('1235', 244, 14), ('1246', 133, 4), ('1345', 377, 2),
    ('1345', 345, 8),
]

def require(condition):
    if not condition:
        raise ArithmeticError("Polynomial comparison failed")

rhs = Counter(mul(S, Q))
for h, m, c in rows:
    rhs.update(orbit(mul({word(m): c}, theta(*word(h)))))
require(F == poly(rhs.items()))
require(all(len(m)==4 and sq(m)==0 for m in Q))
for p in (Q, F, orbit({word(5899999): 1})):
    require(poly(T(m, v) for m, v in p.items()) == poly((m, 4*v) for m,v in p.items()))
print("Identity (1) and doubling eigenvalues agree.")
print("Support sizes of B, C, Q and F11:", len(B), len(C), len(Q), len(F))
print("Quartic representatives and complementary triples:")
short = Counter()
for a,b in [(1,2),(1,3),(2,3),(1,4)]:
    m=tuple(sorted([a,b,a+b,b-a]))
    triples=sorted(n for n in C3 if sq(n+m)==0)
    print(digits(m),B[m],*(digits(n) for n in triples))
    for n in triples:
        short.update(orbit({m+n:B[m]*C3[n]}))
require(poly(short.items())==F)
print("Nonzero orbit coefficients:")
for m in reps(7):
    if m in F:
        print(digits(m),F[m])

def degree(m):
    return sum((9-i)*(10-i)//2 for i in m)

for h in product(range(10),repeat=4):
    p=theta(*h)
    require(word(1157) not in p)
    require(not poly(((degree(m),),v) for m,v in p.items() if degree(m)<10))
require(Q[word(1157)]==14 and G[word(1157)]==13)
require(sum(v for m,v in Q.items() if degree(m)==9)%19 == 1)
print("All 10000 reduced tuples give zero at 1157 and below degree 10 under the power substitution.")
print("Coefficients at 1157 for Q and the weight-nine part of C^4:",Q[word(1157)],G[word(1157)])
H=orbit({word(5899999):1})
require(len(H)==9 and all(sq(m)==0 for m in H))
orders=[degree(m) for m in H]
require(orders==[11,201,182,106,30,106,87,49,68])
require([degree(m) for m in S]==[40,59,21])
print("Initial exponents for H:",*orders)

# The three possible monomial orbits, in lexicographic order.
require(reps(4) == [word(i) for i in (1114,1157,1239)])
U,V,W = [orbit({m:1}) for m in reps(4)]
K = poly(list(U.items())+list(V.items())+[(m,8*v) for m,v in W.items()])
annihilator = [
    ('0128',457,9), ('0148',118,13), ('0159',158,5),
    ('0236',255,4), ('0246',355,10), ('0268',456,13),
    ('1246',477,14), ('1268',449,13), ('1347',257,4),
    ('2369',112,18), ('3469',238,1), ('4578',139,15)]
terms = Counter()
for h,m,c in annihilator:
    terms.update(orbit(mul({word(m):c},theta(*word(h)))))
require(poly(terms.items()) == mul(S,K))
for h in combinations(range(10),4):
    if sq(h)==0:
        require(not orbit(theta(*h)))
def initial(p):
    # Only P_1 has a linear term in y = q^19.
    low = sum(v for m,v in p.items() if degree(m)==9)
    high = sum(v for m,v in p.items() if degree(m)==28)
    high -= sum(m.count(1)*v for m,v in p.items() if degree(m)==9)
    return low % 19, high % 19
require(initial(V)==(15,3) and initial(W)==(0,18) and initial(Q)==(1,17))
columns = list(zip(*map(initial, (U,V,W))))
def matches(coords):
    return tuple(sum(x*y for x,y in zip(coords,col)) % 19 for col in columns) == (1,17)
solutions = {v for v in product(range(19),repeat=3) if matches(v)}
require(solutions == {(t,(14+t)%19,(6+8*t)%19) for t in range(19)})
print("The two coefficients select the affine line among all 6859 triples.")
require(K[word(1157)]==1)
print("Identity (2) holds. The weight-nine eigenquartics give 19 distinct cofactor classes.")

# Compute Table 1 twice, first via B and then directly from Euler's product.
from math import comb
def euler_factors(p, n, power=1):
    for _ in range(power):
        for i in range(len(p)-1,n-1,-1):
            p[i]=(p[i]-p[i-n])%19

f=[1]+[0]*(19*13-1)
for n in range(1,len(f)):
    euler_factors(f,n,10)
components=[[0]*13 for _ in range(19)]
for m,c in B.items():
    j,r=divmod(degree(m)-30,19)
    p=[0]*j+[c]+[0]*(12-j)
    for i in m:
        euler_factors(p,i)
        euler_factors(p,19-i)
    components[r]=[(x+y)%19 for x,y in zip(components[r],p)]

def exponents(h):
    b=[0]
    e=[0]
    for n in range(1,12):
        b.append((-n*h[n]-sum(h[n-i]*b[i] for i in range(1,n)))%19)
        e.append((b[n]-sum(d*e[d] for d in range(1,n) if n%d==0))*pow(n,-1,19)%19)
    return e
differences=[]
for r,row in enumerate(components):
    require(row == f[r::19])
    if r==17:
        require(not any(row))
        continue
    v=int(r in (6,13))
    require(not any(row[:v]) and row[v]!=0)
    e=exponents([x*pow(row[v],-1,19)%19 for x in row[v:v+12]])
    differences.append((e[8]-e[11])%19)
require(differences==[3,15,10,10,15,5,13,7,10,17,11,8,12,11,12,18,13,9])
print("Euler exponent differences in ascending order of r, omitting 17:", *differences)

