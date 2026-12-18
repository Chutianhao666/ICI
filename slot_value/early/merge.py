import csv
import sys
from study import write
from model import CASES

def merge(folder,out):
    for stem in ['main','pairs']:
        rows=[]
        for j in range(4):
            with open(folder+'/'+stem+str(j)+'.csv') as f:
                rows.extend(csv.DictReader(f))
        rows.sort(key=lambda x:list(CASES).index(x['case']))
        write(out+stem+'.csv',rows)
if __name__=='__main__':merge(*sys.argv[1:])
