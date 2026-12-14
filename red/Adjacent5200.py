"""Cross-check new 5200 strip metadata, independent PSD closure. Optional spatial subchecks."""
import json,sys
from fractions import Fraction as Q
from hashlib import sha256
from AdjacentPSD import ROOT,upper,verify,need
from AdjacentSpatial import verify as spatial
if __name__=='__main__':
    folder=ROOT/'high'/'joint'/'tables5200'
    files=sorted(folder.glob('*.json'))
    need(len(files)==38)
    vals=[]
    for f in files:
        row=json.loads(f.read_bytes())
        x,y,l,h=[row[k] for k in ['lo','hi','wl','wh']]
        need(row['ml']==0 and row['mh']==6000 and 6800<=x<y<=9450 and 4400<=l<h<=5200)
        need(row.get('ticks',[200,400,600,850,1000,1250,1500,2000])==[200,400,600,850,1000,1250,1500,2000])
        vals.append((x,y,l,h,f,row))
    aa=sorted({6800,9450,*[i for r in vals for i in r[:2]]})
    ww=sorted({4400,5200,*[i for r in vals for i in r[2:4]]})
    for u,v in zip(aa,aa[1:]):
        for i,j in zip(ww,ww[1:]):
            need(sum(x<=u<v<=y and l<=i<j<=h for x,y,l,h,*_ in vals)==1,'coverage',u,v,i,j)
    print('PASS coverage',len(aa)-1,len(ww)-1)
    for x,y,l,h,f,row in vals:
        threshold=upper(row)
        if len(sys.argv)==1:
            K,loss=verify(row,threshold)
            print('PASS',f.name,sha256(f.read_bytes()).hexdigest(),threshold,'K',K,'error',float(loss),flush=True)
        elif str(x) in sys.argv[2:]:
            parts=int(sys.argv[1])
            value=threshold+Q(1,1000)
            c=sum(spatial(row,value,z,parts) for z in range(parts))
            print('PASS',f.name,sha256(f.read_bytes()).hexdigest(),threshold,'spatial leaves',c,flush=True)
