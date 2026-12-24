import os,re,collections,sys
W=int(sys.argv[1]) if len(sys.argv)>1 else 10
dirs=['general','linalg','mesh','fem']
files={}
for d in dirs:
  for dp,_,fs in os.walk(d):
    if 'moonolith' in dp: pass
    for f in fs:
      if f.endswith(('.cpp','.hpp')):
        p=os.path.join(dp,f); lines=[]
        for i,l in enumerate(open(p,errors='ignore')):
          t=l.strip()
          if not t or t.startswith('//') or t in ('{','}','};','#endif','else','public:','private:','protected:') : continue
          lines.append((i+1,re.sub(r'\s+',' ',t)))
        files[p]=lines
tot=sum(len(v) for v in files.values())
win=collections.defaultdict(list)
for p,ls in files.items():
  for k in range(len(ls)-W+1):
    win[hash(tuple(t for _,t in ls[k:k+W]))].append((p,k))
dupline=set()
pairs=collections.Counter()
for h,occ in win.items():
  if len(occ)>1:
    for p,k in occ:
      for j in range(k,k+W): dupline.add((p,j))
    fs=sorted(set(p for p,_ in occ))
    for a in range(len(fs)):
      for b in range(a+1,len(fs)): pairs[(fs[a],fs[b])]+=1
    if len(fs)==1: pairs[(fs[0],fs[0])]+=1
print(f"significant lines {tot}; lines inside a duplicated {W}-line window: {len(dupline)} ({100*len(dupline)/tot:.1f}%)")
bydir=collections.Counter(p.split('/')[0] for p,_ in dupline); tdir=collections.Counter()
for p,ls in files.items(): tdir[p.split('/')[0]]+=len(ls)
for d in dirs: print(d, bydir[d], tdir[d], f"{100*bydir[d]/tdir[d]:.1f}%")
print("top file pairs (number of shared windows):")
for (a,b),c in pairs.most_common(25): print(c,a,b)
