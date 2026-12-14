from pathlib import Path
import ast,json
def convert(f):
 data=json.loads(f.read_text())
 a,m,w,l=ast.literal_eval(f.stem)
 p=[round(i*10**9) for i in data["row"][:-1]]
 for i in (22,23,26,27,28,31):p[i]=0
 for i in [*range(20,32),*range(35,46),*range(62,62+len(data["cuts"]))]:p[i]=max(0,p[i])
 for i in range(62+len(data["cuts"])+2,len(p),5):
  for j in range(i+1,i+5):p[j]=max(0,p[j])
 return dict(lo=round(a*1e4),hi=round(a*1e4),ml=0,mh=round(m*1e4),wl=round(l*1e4),wh=round(w*1e4),cuts=data['cuts'],dim=data['D'],left=p,right=p)
if __name__=='__main__':
 from ConeSpace import audit,F
 for f in Path('cone8').glob('*.json'):
  t=convert(f)
  d=Path('cexact');d.mkdir(exist_ok=True)
  (d/f.name).write_text(json.dumps(t))
  try:print(f.stem,audit(t,F(1,30)),flush=True)
  except Exception as e:print(f.stem,type(e),str(e)[:110],flush=True)
