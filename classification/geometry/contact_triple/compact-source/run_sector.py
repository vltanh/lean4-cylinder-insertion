from pathlib import Path
import sys, subprocess
from os import environ
src,tag,exe=sys.argv[1:4]
folder=Path(tag)
folder.mkdir(exist_ok=True)
rows=[];sums=[0,0]
with open(src) as f:
 header=f.readline()
 for l in f:
  if l.startswith('E '):
   k=int(l.split(maxsplit=4)[3]);rows.append((l,k));sums[0]+=1;sums[1]+=k
  elif l.startswith('end '):
   assert list(map(int,l.split()[1:]))==sums
chunk=[];weight=0;splits=[]
for l,k in rows:
 if chunk and (weight+k>5000 or len(chunk)>=100):splits.append(chunk);chunk=[];weight=0
 chunk.append((l,k));weight+=k
if chunk:splits.append(chunk)
assert sum(len(block) for block in splits)==sums[0]
assert sum(sum(k for _,k in block) for block in splits)==sums[1]
n=int(header.split()[1])*2;bin=header.split()[2];mode=header.split()[5]
for i,block in enumerate(splits):
 inpath=folder/f'in_{i:03}.dat';outpath=folder/f'out_{i:03}.dat';logpath=folder/f'out_{i:03}.log'
 with open(inpath,'w') as f:
  f.write(header);f.writelines(l for l,k in block);f.write(f'end {len(block)} {sum(k for _,k in block)}\n')
 prior=outpath.read_text().splitlines() if outpath.exists() else []
 if not prior or not prior[-1].startswith('end '):
  with open(logpath,'w') as f:subprocess.run([exe,str(n),bin,str(outpath),mode,str(inpath)],stdout=f,stderr=subprocess.DEVNULL,check=True)
 print(i+1,len(splits),outpath.read_text().splitlines()[-1],flush=True)
