"""Read the archived numerical records without importing a numerical solver."""
from collections import Counter
import json
import math
from pathlib import Path

def need(condition,label):
    if not condition:
        raise ValueError(label)

def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding='utf-8'))

def audit(data,mesh):
    info=data['info']
    need((info['seed'],info['threads'],info['tolerance'],info['near'])==(3,1,1e-6,1e-3),'settings')
    rows=data['random']
    need(len(rows)==400,'random count')
    statuses=Counter()
    for i,row in enumerate(rows):
        A=i%2==0
        a,b=row['a'],row['b']
        need(row['index']==i//2 and row['metric']==('A' if A else 'G'),'paired order')
        need(.2<=a<3 and .2<=b<3 and row['weights']==[0,0,1],'schedule')
        need((a,b)==(rows[i-i%2]['a'],rows[i-i%2]['b']),'pair match')
        H=1/(1+2*(a+b)) if A else 1/(1+a+b)**2
        K=max((a-1)**2*(b-1)**2,(b-1)**2/(1+a)**2,
              (a-1)**2/(1+2*b if A else (1+b)**2))
        ex=row['value']/H-1
        for key,value in [('H',H),('K',K),('excess',ex)]:
            need(math.isfinite(value) and math.isclose(value,row[key],rel_tol=1e-12,abs_tol=1e-13),
                 'derived value '+key)
        amb=abs(ex)<1e-6 and abs(K/H-1)<1e-3
        decision='ambiguous' if amb else ('agree' if (ex>1e-6)==(K>H) else 'disagree')
        need(decision==row['decision']=='agree','decision')
        statuses[row['status']]+=1
    need(statuses=={'optimal':340,'optimal_inaccurate':60},'random statuses')
    examples=data['examples']
    need(len(examples)==8,'example rows')
    for i,(metric,b,den,lo,up) in enumerate([
        ('A',1.2,156,16/85,196/1105),('G',1.2,36,16/121,78/605),
        ('A',1.5,249,4/25,64/415),('G',math.sqrt(2),72,0.64/(1+math.sqrt(2))**2,
                                 .632/(1+math.sqrt(2))**2)]):
        end,avg=examples[2*i:2*i+2]
        for row in [end,avg]:
            need((row['a'],row['b'],row['metric'])==(1.8,b,metric),'example steps')
        need(end['weights']==[0,0,1] and avg['weights']==[4/den,5/den,(den-9)/den],'example weights')
        need(abs(end['value']-lo)<1.e-6 and 0<=avg['value']<=up+1.e-6,'numerical example')
    need(Counter(x['status'] for x in examples)=={'optimal':7,'optimal_inaccurate':1},'example statuses')
    need(Counter(x['metric'] for x in mesh)=={'A':10,'G':10},'mesh size')
    counts=Counter()
    for x in mesh:
        counts.update(x['statuses'])
        need(abs(x['with_x2'][0]-x['best'])<1.5e-9,'extra site')
    need(counts=={'optimal':7717,'optimal_inaccurate':767},'mesh counts')

if __name__=='__main__':
    data,mesh=read('random.json'),read('simplex.json')
    audit(data,mesh)
    print('PASS archive consistency: 200 pairs x 2 metrics, 8 examples, 20 mesh summaries')
    for row,key,bad,reason in [(data['random'][0],'status','optimal_fake','random statuses'),
                               (data['random'][1],'decision','ambiguous','decision'),
                               (data['examples'][1],'weights',[0,0,1],'example weights'),
                               (mesh[0],'statuses',{},'mesh counts')]:
        old=row[key]
        row[key]=bad
        try:
            audit(data,mesh)
        except ValueError as error:
            need(str(error)==reason,'wrong rejection')
        else:
            raise RuntimeError('accepted corrupted archive '+key)
        finally:
            row[key]=old
    print('PASS four numerical-record controls. No optimization performed.')
