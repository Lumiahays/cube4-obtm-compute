"""Offline handoff for an empty work queue. Python 3.10+, standard library."""
from hashlib import sha256
from itertools import product
from pathlib import Path
from zipfile import ZipFile, ZipInfo
import json
import re
import sys

ROOT = Path(__file__).resolve().parent
FILES = ('GEMINI_TASK.md', 'candidates.json', 'handoff.py', 'pending.json', 'results.json')
AXES = ('RL', 'UD', 'FB')
LEVELS = (-3, -1, 1, 3)
WINGS = [v for v in product(LEVELS, repeat=3) if sum(abs(i)==3 for i in v)==2]
CORNERS = ('URF','UFL','ULB','UBR','DFR','DLF','DRB','DBL')

def require(ok, message):
    if not ok:
        raise ValueError(message)

def turn(p, a, n):
    x = list(p)
    i, j = (a+1)%3, (a+2)%3
    for _ in range(n%4):
        x[i], x[j] = -x[j], x[i]
    return tuple(x)

def corner(name):
    return tuple(3 if pair[0] in name else -3 for pair in AXES)

def face(label):
    return tuple(int(label==pos)-int(label==neg) for pos, neg in AXES)

def stickers():
    # Key = original (cubie centre, sticker normal). Value = current pair.
    state = {}
    for p in product(LEVELS, repeat=3):
        for i, x in enumerate(p):
            if abs(x)==3:
                n = tuple(x//3 if i==j else 0 for j in range(3))
                state[p,n] = (p,n)
    require(len(state)==96, 'facelet count')
    return state

def play(state, word):
    for token in word.split():
        m = re.fullmatch(r"([RLUDFB])(w?)(2|')?", token)
        require(m, 'invalid OBTM token')
        f, wide, suffix = m.groups()
        axis = next(i for i, pair in enumerate(AXES) if f in pair)
        sign = face(f)[axis]
        q = sign * {None:-1, "'":1, "2":2}[suffix]
        for key, (p,n) in state.items():
            if sign*p[axis] >= (1 if wide else 3):
                state[key] = turn(p,axis,q), turn(n,axis,q)

def projected(state):
    # The DBL piece supplies an orthonormal frame for all pieces at once.
    axes = [state[corner('DBL'),face(f)][1] for f in 'LDB']
    def fix(v):
        return tuple(-sum(x*y for x,y in zip(v,d)) for d in axes)
    for src,dst in zip(CORNERS, ('ULB','UFL','URF','UBR','DFR','DLF','DRB','DBL')):
        for a,b in zip(src,dst):
            p,n = state[corner(src),face(a)]
            require((fix(p),fix(n))==(corner(dst),face(b)), 'corner target or twist')
    return WINGS.index(fix(state[WINGS[0],face('L')][0]))

def check_controls(inputs, results):
    checked = []
    for control in inputs['controls']:
        key = control['id']
        rec = results['controls'][key]
        state = stickers()
        play(state, control['scramble'])
        slot = projected(state)
        require(slot==rec['wing_to'], 'marked wing mismatch')
        play(state, rec['solution'])
        require(state==stickers(), 'solution does not return every sticker')
        cost = len(rec['solution'].split())
        require(cost==rec['solution_cost']<=35, 'solution cost')
        checked.append(key)
        print(key, 'wing 0 ->', slot, 'verified solution cost', cost)
    require(len(checked)==len(set(checked))==len(results['controls'])==2, 'control IDs')

def digest(data):
    return sha256(data).hexdigest()

def manifest(items):
    return ''.join(f'{digest(items[k])}  {k}\n' for k in sorted(items)).encode()

def zipout(name, items):
    path = Path(name)
    with ZipFile(path, 'x') as z:
        for k in sorted(items):
            info = ZipInfo(k, date_time=(1980,1,1,0,0,0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, items[k])
    print(digest(path.read_bytes()), name)

def main(mode):
    data = {k:(ROOT/k).read_bytes() for k in FILES}
    sums = manifest(data)
    require(sums==(ROOT/'SHA256SUMS').read_bytes(), 'manifest mismatch')
    inputs, results, queue = [json.loads(data[k+'.json']) for k in ('candidates','results','pending')]
    require(inputs['candidates']==queue['shards']==queue['candidate_ids']==[] and
            results['candidates']=={} and queue['status']=='NO_WORK' and
            not results['excluded_through_35'], 'unexpected work, stop for a reviewed release')
    if mode=='verify':
        check_controls(inputs,results)
    elif mode=='pack':
        zipout('cube4-obtm-witness-pilot-public.zip',dict(data,SHA256SUMS=sums))
    elif mode=='resume':
        report = {'status':'NO_WORK','excluded_through_35':[], 'completed_shards':[],
                  'pending_shards':[], 'input_manifest_sha256':digest(sums),
                  'reason':'No full-state hard candidate. The controls have known short solutions.'}
        files = {'results.json':(json.dumps(report,indent=2)+'\n').encode(),
                 'run.log':b'Input hashes OK. NO_WORK. Zero candidates, no shards started, no exclusion.\n',
                 'pending.json':data['pending.json']}
        print('NO_WORK. No search started.')
        zipout('gemini-witness-results.zip',dict(files,SHA256SUMS=manifest(files)))
    else:
        raise SystemExit('usage: python3 handoff.py resume|verify|pack')

if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)==2 else '')
