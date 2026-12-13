from inputs import *
from replay import RS,run
def export(tag,key,name):
    d=Data(tag)
    src=json.loads((OUT/(tag+'_'+key+'.json')).read_text())
    output=OUT/(tag+'_'+name+'.csv')
    rows=[]
    for j,e in enumerate(src['events']):
        rows.append(dict(event=j+1,left=e['left'],right=e['right'],old=e['old'],new=e['new'],
          trigger=d.genes[e['trigger']],members=';'.join(d.genes[e['genes']])))
    pd.DataFrame(rows).to_csv(output,index=False)
    return output
if __name__=='__main__':
    for tag in ['refit','linear']:
        file=export(tag,'5e-08','events')
        run([RS,'--vanilla','native.R',RAW,tag,file],check=True)
