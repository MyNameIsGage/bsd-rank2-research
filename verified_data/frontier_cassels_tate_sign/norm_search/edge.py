"""Compare the target to arbitrary ordered-edge weights at each second-field embedding."""
from collections import defaultdict, Counter
from itertools import permutations
import json
import run

run.SOURCE+='\nperms()=vector(24,i,concat(1,Vec(numtoperm(4,i-1))+vector(4,j,1)));\nranks(blocks)=apply(b->rankCert(b,[]),blocks);'
cycles=run.call('perms',[])
edges=list(permutations(range(1,6),2))
results=[]
for path in sorted(run.HERE.glob('[0-9]*.json')):
    data=json.loads(path.read_text())
    groups=defaultdict(list)
    for (i,b,a),string in zip(data['embedding_keys'],data['rows_as_base5_digits']):
        groups[b,a].append((cycles[i],int(string[-1])))
    prime=dict(prime=data['prime'],tests=[])
    for steps in [(1,),(1,2)]:
        blocks=[]
        labels=[]
        for key,collection in groups.items():
            assert len(collection)==12
            block=[]
            for cycle,target in collection:
                row=[]
                for k in steps:
                    used={(cycle[i],cycle[(i+k)%5]) for i in range(5)}
                    row.extend(int(e in used) for e in edges)
                block.append(row+[target])
            labels.append(key)
            blocks.append(block)
        ranks=run.call('ranks',[blocks]); found=[]
        for label,block,(r,aug,dual,sol) in zip(labels,blocks,ranks):
            if aug>r:
                assert [sum(row[j]*e for row,e in zip(block,dual))%5 for j in range(len(block[0]))]==[0]*(len(block[0])-1)+[1]
            else:
                assert all(sum(x*y for x,y in zip(row[:-1],sol))%5==row[-1] for row in block)
            found.append([label,r,aug,dual])
        prime['tests'].append(dict(steps=steps,blocks=found))
        print(prime['prime'],steps,dict(Counter((s[1],s[2]) for s in found)))
    results.append(prime)
(run.HERE/'edge-incidence.json').write_text(json.dumps(results,separators=(',',':'))+'\n')
