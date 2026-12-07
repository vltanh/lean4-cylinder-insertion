from pathlib import Path
import sys
source, target, lo, hi = sys.argv[1:]
lo,hi=int(lo),int(hi)
with open(source) as f:
 h=f.readline()
 n=int(h.split()[1]); nk=n*n//8; count=0; poses=0
 with open(target,'w') as out:
  out.write(h)
  for line in f:
   if not line.startswith('E '):continue
   p,q,k,rest=line[2:].split(maxsplit=3)
   if lo<=int(p)//nk<=hi:
    if len(rest.split())!=int(k):raise ValueError('incomplete data')
    out.write(line);count+=1;poses+=int(k)
  out.write(f'end {count} {poses}\n')
print(count,poses)
