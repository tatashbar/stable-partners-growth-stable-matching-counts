"""Squared Frobenius norms in the four-partner theorem.

A star encodes forced same-event identifications between the center
and its leaves. Enumerate every chronology on the block, relaxing all
physical constraints except that no internal swap can immediately
undo the same internal swap on both participating chains.
"""
from collections import Counter
from itertools import combinations_with_replacement as multisets

def squared_norm(events):
    rows = Counter()
    def walk(j, closed, key):
        if j==len(events):
            rows[key]+=1
            return
        mask, external = events[j]
        walk(j+1,closed|mask,key)
        if not mask & closed:
            walk(j+1,closed,key|(external<<j))
    walk(0,0,0)
    norm=sum(t*t for t in rows.values())
    if norm==10 and max(mask for mask,_ in events)<=3:
        assert len(rows)==7
    return norm

def check(d,edges):
    n = len(edges)+1
    degree = [d]+[3]*(n-1)
    pos = [0]*n
    events = []
    last = [0]*n
    count,maximum = 0,0
    example = None
    def visit():
        nonlocal count,maximum,example
        if pos==degree:
            count+=1
            score=squared_norm(events)
            if n==2 and score==10:
                assert d==3
                assert sum(1 for mask,e in events if not e)==1
                assert sum(1 for mask,e in events if e and mask in (1,2))==4
            if score>maximum:maximum=score;example=events[:]
            return
        for mask in range(1,1<<n):
            group=[i for i in range(n) if mask >> i & 1]
            if any(pos[i]==degree[i] for i in group):continue
            if any(((0 in group) and pos[0]==a)!=((i in group) and pos[i]==b)
                   for i,(a,b) in enumerate(edges,1)):continue
            for external in (0,1):
                if not external:
                    if len(group)==1:continue
                    if len(group)==2 and all(last[i]==mask for i in group):continue
                previous=last[:]
                for i in group:
                    pos[i]+=1
                    last[i]=0 if external else mask
                events.append((mask,external))
                visit()
                events.pop()
                for i in group:pos[i]-=1
                last[:]=previous
    visit()
    return count,maximum,example

for n in range(2,5):
    total,best=0,0
    for d in range(1,4):
        links=[(a,b) for a in range(d) for b in range(3)
               if b==1 or (d==3 and a==1)]
        for edges in multisets(links,n-1):
            if sum(b!=1 for a,b in edges)>1:continue
            if n==4 and len({a for a,b in edges})<3:continue
            count,maximum,example=check(d,edges)
            total+=count
            best=max(best,maximum)
            assert maximum**2<=10**n, (n,d,edges,maximum,example)
    print("star",n,"histories",total,"maximum",best,flush=True)
