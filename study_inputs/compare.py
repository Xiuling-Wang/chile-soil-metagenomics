"""Compare recalculated estimates with the public reference, allowing rounding."""
from pathlib import Path
import csv,math
def equal(x,y):
    if x==y:return True
    try:return math.isclose(float(x),float(y),abs_tol=1e-8,rel_tol=1e-7)
    except ValueError:return False
for path in sorted(Path('study_inputs/audit/results').glob('*.tsv')):
    with path.open() as a,(Path('validation')/path.name).open() as b:
        expected=list(csv.reader(a,delimiter='\t'))
        actual=list(csv.reader(b,delimiter='\t'))
        if not expected or len(actual)!=len(expected):raise ValueError(path.name)
        for i,(x,y) in enumerate(zip(expected,actual),1):
            if len(x)!=len(y) or not all(equal(c,d)for c,d in zip(x,y)):
                raise ValueError((path.name,i))
        print(path.name,len(expected)-1,'rows matched')

