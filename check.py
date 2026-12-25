# independent checker: python3 check.py file n d [w]
# file: codewords, one per line (# lines ignored). The code C is given as a reverse-complement
# closed set S = C u rc(C) OR as representatives; we test the definition directly on the set
# given and report the RC-code size |S|/2 if S is rc-closed, else |S|.
import sys, itertools
f,n,d=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); w=int(sys.argv[4]) if len(sys.argv)>4 else n//2
W=[l.strip() for l in open(f) if l.strip() and not l.startswith('#')]
comp={'A':'T','T':'A','C':'G','G':'C'}
rc=lambda s:''.join(comp[c] for c in reversed(s))
assert all(len(x)==n and set(x)<=set('ACGT') for x in W),'length/alphabet'
assert all(sum(c in 'CG' for c in x)==w for x in W),'GC content'
assert len(set(W))==len(W),'duplicates'
S=set(W); closed=all(rc(x) in S for x in W)
if closed:
    # choose representatives: one of each {x, rc x}
    C=[x for x in W if x<rc(x)]; assert len(C)*2==len(W)
else: C=W
ham=lambda a,b:sum(p!=q for p,q in zip(a,b))
m=min(ham(a,b) for a,b in itertools.combinations(C,2))
m2=min(ham(a,rc(b)) for a in C for b in C)
print(f'OK? size={len(C)} rc-closed-input={closed} minHam={m} minHamRC(incl. self)={m2} -> valid={m>=d and m2>=d}')
