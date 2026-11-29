import re,json,sys,time,urllib.request,unicodedata,html
bib=open(sys.argv[1]).read(); tex=open(sys.argv[2]).read()
tc=re.sub(r'(?<!\\)%.*','',tex)
cited=[]
for c in re.findall(r'\\cite\{([^}]+)\}',tc):
    for x in c.split(','):
        x=x.strip()
        if x not in cited: cited.append(x)
entries={}
for m in re.finditer(r'@(\w+)\{([^,]+),(.*?)\n\}',bib,re.S):
    body=m.group(3); f={}
    for k,v in re.findall(r'(\w+)\s*=\s*\{((?:[^{}]|\{[^{}]*\}|\{(?:[^{}]|\{[^{}]*\})*\})*)\}',body): f[k.lower()]=v
    entries[m.group(2).strip()]=(m.group(1),f)
def norm(s):
    s=re.sub(r'\\[a-zA-Z]+|[{}$\\^_~\'"`]','',s); s=unicodedata.normalize('NFKD',html.unescape(s))
    return re.sub(r'[^a-z0-9]','',s.lower())
def get(url):
    req=urllib.request.Request(url,headers={'User-Agent':'refcheck/1.0'})
    return urllib.request.urlopen(req,timeout=30).read().decode()
out=[]
print("cited",len(cited),"in bib",len(entries),"uncited bib entries:",[k for k in entries if k not in cited])
for k in cited:
    typ,f=entries[k]; doi=f.get('doi'); ep=f.get('eprint'); notes=[]
    btitle=norm(f.get('title','')); bauth=f.get('author',''); first=norm(bauth.split(' and ')[0].split(',')[0]); nauth=len(bauth.split(' and '))
    if doi:
        try:
            w=json.loads(get('https://api.crossref.org/works/'+doi))['message']
            ct=norm(w.get('title',[''])[0]); 
            if ct[:40]!=btitle[:40] and ct not in btitle and btitle not in ct: notes.append('TITLE? cr="%s"'%w.get('title',[''])[0][:90])
            ca=w.get('author',[])
            if ca and norm(ca[0].get('family',''))!=first: notes.append('FIRST AUTHOR? cr=%s'%ca[0].get('family'))
            if ca and len(ca)!=nauth: notes.append('NAUTH bib %d cr %d'%(nauth,len(ca)))
            cy=(w.get('published-print') or w.get('published-online') or w.get('issued'))['date-parts'][0][0]
            if str(cy)!=f.get('year'): notes.append('YEAR bib %s cr %s'%(f.get('year'),cy))
            if f.get('volume') and w.get('volume') and f['volume']!=w['volume']: notes.append('VOL bib %s cr %s'%(f['volume'],w['volume']))
            pg=w.get('page') or w.get('article-number')
            if f.get('pages') and pg and norm(f['pages'].split('--')[0])!=norm(pg.split('-')[0]): notes.append('PAGES bib %s cr %s'%(f['pages'],pg))
        except Exception as e: notes.append('DOI FAIL %s'%e)
        time.sleep(0.3)
    if ep:
        try:
            h=get('https://arxiv.org/abs/'+ep)
            at=norm(html.unescape(re.search(r'<title>\[[^\]]*\]\s*(.*?)</title>',h,re.S).group(1)))
            if at[:35]!=btitle[:35]: notes.append('ARXIV TITLE? "%s"'%re.search(r'<title>(.*?)</title>',h,re.S).group(1)[:90])
            aa=re.findall(r'citation_author" content="([^"]*)',h)
            if aa and norm(aa[0].split(',')[0])!=first: notes.append('ARXIV FIRST AUTHOR %s'%aa[0])
        except Exception as e: notes.append('ARXIV FAIL %s'%e)
        time.sleep(1.0)
    if not doi and not ep: notes.append('no doi/eprint')
    print(('OK  ' if not notes else 'FLAG')+' '+k+' | '+'; '.join(notes)); sys.stdout.flush()
