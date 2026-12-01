"""Orient rank-2 AUCs by the TRAIN direction (a formula with train AUC<0.5 is used flipped), for searches and nulls."""
import json
res = {}
for e in ('S', 'N'):
    d = json.load(open(f'd1_rank2_{e}.json'))
    for k, v in d.items():
        if not isinstance(v, dict): continue
        flip = v['train'] < 0.5
        res[f'{e}:{k}'] = dict(formula=v['formula'], train_oriented=1 - v['train'] if flip else v['train'], test_oriented=1 - v['test'] if flip else v['test'], flipped=flip)
print(json.dumps(res, indent=1)); json.dump(res, open('d1_rank2_oriented.json', 'w'), indent=1)
