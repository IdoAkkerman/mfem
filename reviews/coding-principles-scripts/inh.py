import json,re,collections,functools,sys
r=json.load(open(sys.argv[1]))
par={}
for c in r:
  b=c['base']
  bases=[re.sub(r'\b(public|protected|private|virtual|mfem::|ceed::)','',x).strip().split('<')[0].strip() for x in b.split(',')] if b else []
  bases=[x for x in bases if x and x!=c['name']]
  if c['name'] not in par or bases: par[c['name']]=bases
@functools.lru_cache(None)
def depth(n,guard=0):
  if guard>20 or n not in par or not par[n]: return 0
  return 1+max(depth(b,guard+1) for b in par[n])
withb=[n for n in par if par[n]]
print('classes',len(par),'with base',len(withb),'multiple bases',len([n for n in par if len(par[n])>1]))
print('depth hist',sorted(collections.Counter(depth(n) for n in par).items()))
for n in sorted(par,key=lambda n:-depth(n))[:10]:
  ch=[n]; x=n
  for _ in range(20):
    if not par.get(x): break
    x=max(par[x],key=depth); ch.append(x)
  print(depth(n),' -> '.join(ch))
print(collections.Counter(b for n in par for b in par[n]).most_common(25))
print('Vector children',[n for n in par if 'Vector' in par[n]])
print('multi',[(n,par[n]) for n in par if len(par[n])>1][:25])
