# app/try.mjs (every command of the app in a real Chrome) in parts at the same time: python3 tools/app/app_try.py [parts, 3]. About a third of the time; the answer is that of all parts
import subprocess,sys,os,re,glob,json
n=int(sys.argv[1]) if len(sys.argv) > 1 else 3; os.makedirs("build/shots", exist_ok=True); L=open('app/try.mjs').read().split('\n')
i0=next(i for i,l in enumerate(L) if l.startswith('// ---- made by pointing alone')); iz=next(i for i,l in enumerate(L) if l.startswith('const names = await page.evaluate'))
head=L[:i0]; secs=[]; cur=[]
for l in L[i0:iz]:
    if l.startswith('// ---- ') and cur: secs.append(cur); cur=[]
    cur.append(l)
secs.append(cur); size=[sum(map(len,s)) for s in secs]; total=sum(size); parts=[[] for _ in range(n)]; k=0; acc=0
for i,s in enumerate(secs):
    parts[min(n-1,int(acc*n/total))].append(i); acc+=size[i]
pw=os.environ.get('PLAYWRIGHT') or sorted(glob.glob(os.path.expanduser('~/.npm/_npx/*/node_modules/playwright-core')))[0]; P=[]
for k,p in enumerate(parts):
    if not p: continue
    body=[]
    for i in range(p[0]): body+= [l for l in secs[i] if l.startswith('const ')]
    for i in p: body+=secs[i]
    tail=['console.log("USED " + JSON.stringify([...used])); if (%d === 0) console.log("NAMES " + JSON.stringify(await page.evaluate(() => Object.keys(COMMANDS)))); ok(errors === 0, `${errors} errors on the page`); await browser.close(); console.log(`PART ${n} ${bad}`); process.exit(bad ? 1 : 0);'%k]
    f='app/.try_part%d.mjs'%k; open(f,'w').write('\n'.join(head+body+tail)); P.append((f,subprocess.Popen(['node',f,'build/wasm/geonel-app.html','build/shots'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env={**os.environ,'PLAYWRIGHT':pw})))
used=set(); names=[]; checks=bad=0
for f,p in P:
    out=p.communicate()[0]; os.remove(f); done=False
    for l in out.split('\n'):
        if l.startswith('USED '): used|=set(json.loads(l[5:]))
        elif l.startswith('NAMES '): names=json.loads(l[6:])
        elif l.startswith('PART '): a,b=map(int,l.split()[1:]); checks+=a; bad+=b; done=True
        elif l.strip(): print(l)
    if not done: print('FAILED a part did not end'); bad+=1
for k in names:
    checks+=1
    if k not in used: print('FAILED',k,'is tried here'); bad+=1
print('app in Chrome: %d checks, %d failed'%(checks,bad)); sys.exit(1 if bad else 0)
