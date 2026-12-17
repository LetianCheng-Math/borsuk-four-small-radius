"""Compare the printed tables with both verifiers and check the log totals."""
from pathlib import Path
from fractions import Fraction as Q
import re
import os
import obstruction as o

os.chdir(Path(__file__).resolve().parent)
def read(name):
    return Path(name).read_text(encoding='utf8')

printed = sorted(tuple(map(int, v)) for v in re.findall(
    r'\[(\d+),(\d+)\]\$\s*&\.(\d{4})',read('phases.tex')))
source = [tuple(map(int,v)) for v in re.findall(
    r'\{(\d+),(\d+),\{(\d+)\}\}',read('verify.cpp'))]
assert printed == source and len(printed) == 17
assert printed[0][0] == 0 and printed[-1][1] == 396
assert all(a[1]==b[0] for a,b in zip(printed,printed[1:]))
table = read('example.tex').split(r'\midrule')[1].split(r'\bottomrule')[0]
rows = [tuple(Q(s.strip())*10**6 for s in line.split('&'))
        for line in table.split(r'\\') if line.strip()]
assert len(rows) == len(o.data) == 6
last=0
for (lo,hi,x,y),(a,b,c) in zip(rows,o.data):
    assert (lo,hi,x,y)==(last,c,a,b)
    last=hi
log = [tuple(map(int,v)) for v in re.findall(
    r'test (\d+) \[(\d+),(\d+)\] PASS nodes (\d+) leaves (\d+)',read('run.txt'))]
assert len(log)==18 and 'ALL PASS r=309360/1000000 threshold=309361/1000000' in read('run.txt')
for i,(j,a,b,n,l) in enumerate(log):
    assert i==j and (a,b)==((0,396) if not i else source[i-1][:2]) and n==2*l-1
assert sum(r[3] for r in log)==26176 and sum(r[4] for r in log)==13097
print('PASS both printed tables, interval coverage and recorded counts')
