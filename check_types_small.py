"""Theorem thm_types_8div_small: types 3^a 2^b 1^c with 7a+3b+c=n for n in {15,16,30,31,32,45,...,51}.
col2[n] lists the realizable types and col3[n] the excluded types of Table table_types_small, written as (a,b,c).
A type is derived from a realizable type by replacing a plane with a line and 4 points or with 7 points, or a line with 3 points.
The script checks that no type derived from a realizable type is excluded, and prints the types that are neither derived from a
realizable type nor derive to an excluded type ("open", empty for every n).
Usage: python3 check_types_small.py"""
col2={15:[(1,0,8),(0,5,0)],16:[(0,0,16)],30:[(2,0,16),(1,5,8),(0,10,0)],31:[(1,8,0),(0,9,4)],32:[(0,8,8)],
45:[(3,8,0),(2,9,4),(1,10,8),(0,15,0)],46:[(2,8,8),(1,13,0),(0,14,4)],47:[(2,9,6),(1,12,4),(0,14,5)],48:[(1,11,8),(0,16,0)],49:[(0,14,7)],50:[(0,10,20)],51:[(0,17,0)]}
col3={15:[(2,0,1),(1,1,5),(1,2,2)],16:[(0,1,13)],30:[(3,0,9),(2,1,13),(1,6,5)],31:[(2,0,17),(0,10,1)],32:[(1,0,25),(0,9,5)],
45:[(4,0,17),(2,10,1),(1,11,5)],46:[(3,0,25),(2,9,5),(0,15,1)],47:[(3,0,26),(2,10,3),(1,13,1),(0,15,2)],48:[(2,0,34),(1,12,5)],49:[(1,0,42),(0,15,4)],50:[(1,0,43),(0,11,17)],51:[(1,0,44)]}
def deg(t):
    a,b,c=t
    if a: yield (a-1,b+1,c+4); yield (a-1,b,c+7)
    if b: yield (a,b-1,c+3)
def closure(ts):
    seen=set(ts); st=list(ts)
    while st:
        t=st.pop()
        for u in deg(t):
            if u not in seen: seen.add(u); st.append(u)
    return seen
for n in col2:
    assert all(7*a+3*b+c==n for a,b,c in col2[n]+col3[n]),n
    R=closure(col2[n]); X=set(col3[n])
    allt=[(a,b,c) for a in range(n//7+1) for b in range((n-7*a)//3+1) for c in [n-7*a-3*b]]
    bad=[]; 
    for t in allt:
        if t in R: 
            assert not (closure([t])&X),(n,t)
            continue
        if not (closure([t])&X): bad.append(t)
    print(n,'open:',bad)
