"""Read an existing local guanqun-yang/ArxivDB checkout at the revision in README.
Stream records, do not execute code from the metadata repository.
Usage: python screen.py /path/to/ArxivDB
"""
from pathlib import Path
import json,re,sys
root=Path(__file__).parent
keys=[b'doppler',b'railway',b'train communication',b'prach',b'random access',b'random-access',b'rach ',b'5g-r',b'pusch',b'msga',b'frequency offset',b'dm-rs',b'dmrs',b'frmcs',b'high-speed train',b'high speed train',b'channel aging',b'channel ageing',b'channel estimation',b'channel parameter',b'pilot spacing',b'pilot pattern',b'synchronization signal',b'channel prediction',b'timing advance',b'ofdm',b'channel extrapolation',b'multi-path channel',b'multipath channel',b'subcarrier spacing',b'zc sequence',b'zadoff',b'freight train',b'railroad',b'train-to-ground',b'rail communications',b'mobile communication system for railways',b'velocity ambiguity',b'pilot density',b'sparse pilots']
rr=r'\b(?:5g.r|lte.r|frmcs|gsm.r|hsr|hst)\b|railway|railroad|high.speed train|train.to.ground'
ra=r'\b(?:prach|pusch|msga|msg.a|2sra|rach)\b|(?:two|2).step (?:ra\b|rach\b|random.access)|random.access (?:channel|procedure|preamble)|physical random access channel|random.access protocol|preamble detection'
alias=r'doppler.{0,48}(?:ambigui|alias|unambigu)|(?:ambigu|alias|unambigu).{0,48}doppler|(?:ambigui|unambigui).{0,25}velocity|velocity ambigu'
qs={'rra':[rr,ra],'rgeo':[rr,'doppler|frequency offset','position|location|geometry|direction|angle|velocity|speed information|train speed'],'raf':[ra,'doppler|carrier.frequency offset|time.variant|doubly.selective|delay spread|high.mobility'],'rs':[alias,r'\b(?:ofdm|nr|5g|pilots?|dmrs|prs|prach|pusch|dm.rs|reference signal|communication)\b'],'prachp':[r'\bprach\b|physical random access channel|preamble',r'\bpusch\b|physical uplink shared channel|dm.rs|\bdmrs\b'],'rpath':[rr,'channel model|markov|birth.death|channel sound|multipath|scatterer|channel measur','multi.path|doppler|multipath|stationar|markov|birth.death|scatterer|urban railway'],'r2':[r'(?:two|2).step.{0,15}(?:ra\b|rach\b|random.access)|\bmsga\b|\b2sra\b','access|uplink|preamble|5g|pusch']}
terms={k:[re.compile(r,re.I) for r in v] for k,v in qs.items()}
counts=dict.fromkeys(terms,0)
with open('broad_hits.tsv','w',encoding='utf-8') as out:
 for row in (root/'manifest.txt').read_text().splitlines():
    part,n,m=row.split()
    scanned=kept=0
    with open(Path(sys.argv[1])/part,'rb') as src:
     for line in src:
        scanned+=1
        x=line.lower()
        if not any(w in x for w in keys):continue
        kept+=1
        d=json.loads(line)
        text=re.sub(r'\s+',' ',d['title']+' '+d['abstract']).lower()
        tags=[k for k,v in terms.items() if all(r.search(text) for r in v)]
        for k in tags:counts[k]+=1
        if tags:print(d['id'],','.join(tags),d['title'],file=out,sep='\t')
    assert (scanned,kept)==(int(n),int(m)),part
print(counts)
