import re,sys,os,json
root=sys.argv[1]
dirs=['general','linalg','mesh','fem']
cls_re=re.compile(r'^\s*(?:template\s*<[^>]*>\s*)?(class|struct)\s+(?:MFEM_EXPORT\s+)?(\w+)\s*(final\s*)?(:[^{;]*)?\{',re.M)
def strip_comments(s):
    s=re.sub(r'//[^\n]*','',s)
    s=re.sub(r'/\*.*?\*/','',s,flags=re.S)
    return s
res=[]
for d in dirs:
  for dp,_,fs in os.walk(os.path.join(root,d)):
    for f in fs:
      if not f.endswith('.hpp'): continue
      p=os.path.join(dp,f); rel=os.path.relpath(p,root)
      raw=open(p,errors='ignore').read()
      s=strip_comments(raw)
      for m in cls_re.finditer(s):
        name=m.group(2); start=m.end()
        depth=1;i=start
        while i<len(s) and depth>0:
          c=s[i]
          if c=='{':depth+=1
          elif c=='}':depth-=1
          i+=1
        body=s[start:i]
        # remove nested class bodies crudely: keep only depth-1 text
        top=[];dd=0
        for c in body:
          if c=='{':dd+=1
          elif c=='}':dd-=1
          elif dd==0: top.append(c)
        top=''.join(top)
        n=re.escape(name)
        dtor=re.search(r'~'+n+r'\s*\(\s*\)\s*([^;{]*)(;|$)',top)
        dtor_any=re.search(r'~'+n+r'\s*\(',body) is not None
        dtor_default=bool(re.search(r'~'+n+r'\s*\(\s*\)[^;]*=\s*default',top))
        # inline empty dtor body "{ }" removed by top extraction; detect from body
        dtor_empty=bool(re.search(r'~'+n+r'\s*\(\s*\)\s*(override\s*)?\{\s*\}',body))
        cc=re.search(n+r'\s*\(\s*const\s+'+n+r'(\s*<[^>]*>)?\s*&',top)
        cc_del=re.search(n+r'\s*\(\s*const\s+'+n+r'(\s*<[^>]*>)?\s*&[^)]*\)\s*=\s*delete',top)
        ca=re.search(r'operator\s*=\s*\(\s*const\s+'+n+r'(\s*<[^>]*>)?\s*&',top)
        mc=re.search(n+r'\s*\(\s*'+n+r'(\s*<[^>]*>)?\s*&&',top)
        ma=re.search(r'operator\s*=\s*\(\s*'+n+r'(\s*<[^>]*>)?\s*&&',top)
        rawptr=len(re.findall(r'^\s*(?:const\s+)?[A-Za-z_][\w:<>,]*\s*\*\s*\w+\s*(?:=[^;]*)?;',top,re.M))
        uptr=len(re.findall(r'unique_ptr<',top))
        base=(m.group(4) or '').strip(': \n')
        line=raw.count('\n',0,0)+1
        # line number in raw: find "class name" in raw
        mm=re.search(r'(class|struct)\s+(MFEM_EXPORT\s+)?'+n+r'\b[^;]*?\{',raw)
        ln=raw.count('\n',0,mm.start())+1 if mm else 0
        res.append(dict(file=rel,line=ln,name=name,base=base,dtor=dtor_any,dtor_trivial=dtor_default or dtor_empty,
          cc=bool(cc),cc_del=bool(cc_del),ca=bool(ca),mc=bool(mc),ma=bool(ma),rawptr=rawptr,uptr=uptr,kind=m.group(1)))
json.dump(res,open(sys.argv[2],'w'),indent=0)
print(len(res))
