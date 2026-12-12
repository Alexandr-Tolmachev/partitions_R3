"""Reproduce the two-sided four-part theorem and its extensions."""
import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

ROOT=Path(__file__).resolve().parent
OTHER={5:('0.9102293631',285),6:('0.8284271249',480),7:('0.7863112570',498),
       8:('0.7530802009',480),10:('0.6801256369',12)}

def run(script, *args):
    command = [str(script), *map(str, args)]
    print('Running', ' '.join(command), flush=True)
    start = monotonic()
    subprocess.run([sys.executable, '-B', str(ROOT / script), *command[1:]], check=True)
    print(f'Finished {script} in {monotonic() - start:.1f} s', flush=True)


def other(k,jobs):
    directory=ROOT/'other'/f'k{k}'
    tree=json.loads((directory/'tree.json').read_bytes())
    def referenced(node):
        if node['type']=='leaf':yield node['cert']
        for c in node.get('children',[]):yield from referenced(c)
        if 'child'in node:yield from referenced(node['child'])
    files=list(referenced(tree['root']))
    bound,n=OTHER[k]
    assert tree['parts']==k and len(files)==len(set(files))==n
    assert max(Fraction(json.loads((directory/p).read_bytes())['claimed_diameter']) for p in files)==Fraction(bound)
    run('transfer/atlas/verify_tree_alt.py',directory/'tree.json','--jobs',jobs,'--progress-every',50)

def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise SystemExit('Use Python with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__, epilog=(
        'Start with sample for a short offline check, or all for the complete proof. '
        'Use four for the main upper bound, position for both 450-class traversals, '
        'and other --parts 7 for a single additional tree.'))
    p.add_argument('task',choices=['sample','quick','four','transfer','other','balls','position','examples','all','hashes'])
    p.add_argument('--jobs',type=int,default=2,help='number of worker processes for the geometry (default: 2)')
    p.add_argument('--engine',choices=['clip','triples','python'],default='clip',help='four-part checker: native clip (default), native plane triples, or standard-library Python')
    p.add_argument('--parts',type=int,choices=sorted(OTHER))
    a=p.parse_args()
    if a.jobs<1 or (a.parts is not None and a.task!='other'):p.error('Invalid worker count or selection.')
    if a.task in ('hashes','sample','all'):
        for line in (ROOT/'SHA256SUMS').read_text().splitlines():
            sha,name=line.split('  ',1);assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha,name
        print('PASS manifest',flush=True)
    if a.task in ('quick','sample','all'):
        run('check_lower.py');run('independent_lower.py')
    if a.task in ('four','position','all'):
        run('four/check_final.py','--engine',a.engine,'--jobs',a.jobs)
    if a.task in ('position','all'):
        run('four/check_final.py','--engine',a.engine,'--jobs',a.jobs,'--direct-trials')
    if a.task in ('examples','sample','position','all'):
        run('check_o2.py')
    if a.task in ('transfer','all'):
        run('transfer/atlas/check_atlas.py',4,9,11,12,'--jobs',a.jobs)
    if a.task in ('other','all'):
        for k in ([a.parts] if a.parts else sorted(OTHER)):other(k,a.jobs)
    if a.task in ('balls','all'):
        run('four-balls/verify_balls.py')
        run('four-balls/check_arrangement.py')
    if a.task in ('examples','sample','all'):
        run('retained_edges.py')
        run('four/worked_examples.py')
    print('PASS',a.task,flush=True)
if __name__=='__main__':main()
