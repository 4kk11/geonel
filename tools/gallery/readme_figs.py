#!/usr/bin/env python3
"""readme_figs.py - the two figures of README.md and README.ja.md (measured numbers, how it works), light and dark, English and Japanese -> docs/media/. The numbers stand here: change them together with both files."""
import os, re
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "docs", "media")
F='font-family="-apple-system,BlinkMacSystemFont,Hiragino Sans,Noto Sans JP,sans-serif"'
T={'light':dict(k='#2a2b30',s='#6b6d76',l='#d9dade',t='#ececef',o='#f26a1b',p='#ffffff'),'dark':dict(k='#f1f1ee',s='#9a9ca6',l='#3b3d45',t='#2b2d34',o='#f26a1b',p='#15161a')}
def tx(x,y,s,c,z=13,w=400,a='start'): return f'<text x="{x}" y="{y}" fill="{c}" font-size="{z}" font-weight="{w}" text-anchor="{a}">{s}</text>'
def numbers(c):
    o=[]
    for x in (300,600): o.append(f'<path d="M{x} 8V222" stroke="{c["l"]}"/>')
    o+= [tx(0,22,'正しく解けた丸め',c['k'],14,600),tx(0,42,'開発で使っていない部品、11,099 課題',c['s'],12)]
    for i,(n,v) in enumerate((('geonel',7606),('OCCT',6881),('Rhino 8',6717))):
        y=74+i*46; o+=[tx(0,y,n,c['k'],13,600 if i==0 else 400),tx(262,y,f'{v:,}',c['k'],13,600 if i==0 else 400,'end'),f'<rect x="0" y="{y+8}" width="262" height="10" fill="{c["t"]}"/><rect x="0" y="{y+8}" width="{262*v/11099:.1f}" height="10" fill="{c["o"] if i==0 else c["s"]}"/>']
    x=324; o+=[tx(x,22,'ブール演算の速さ',c['k'],14,600),tx(x,42,'Rhino 8 との比、検査込みの中央値',c['s'],12)]
    for i,(v,a,b) in enumerate((('2.6','開発で使っていない部品','276 演算、50 回目の版'),('7.5','開発で使った部品','144 演算、54 回目の版'))):
        y=98+i*62; o+=[tx(x,y,v+'x',c['o'],36,600),tx(x+92,y-15,a,c['k'],13,600),tx(x+92,y+4,b,c['s'],12)]
    o+=[tx(x,206,'自由曲面 1.2x、部品どうし 1.0x（使っていない部品）',c['s'],11)]
    x=624; w=256; o+=[tx(x,22,'ブール演算の正しさ',c['k'],14,600),tx(x,42,'開発で使っていない部品、390 演算',c['s'],12)]; p=x
    for v,f in ((325,c['k']),(45,c['s']),(20,c['l'])): o.append(f'<rect x="{p:.1f}" y="82" width="{w*v/390-2:.1f}" height="22" fill="{f}"/>'); p+=w*v/390
    for i,(n,v,f) in enumerate((('正しい',325,c['k']),('未判定',45,c['s']),('答えなし',20,c['l']),('誤り',0,c['o']))): y=132+i*24; o+=[f'<rect x="{x}" y="{y-10}" width="11" height="11" fill="{f}"/>',tx(x+20,y,n,c['k'],13,600 if v==0 else 400),tx(x+w,y,str(v),c['o'] if v==0 else c['k'],13,600 if v==0 else 400,'end')]
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 230" role="img" {F}>{"".join(o)}</svg>'
def flow(c):
    def box(x,y,w,h,a,b,f=None,dash=False):
        k=c['p'] if f else c['k']; return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{f or "none"}" stroke="{f or c["k"]}" {"stroke-dasharray=\"5 4\"" if dash else ""}/>'+tx(x+w/2,y+h/2-3,a,k,14,600,'middle')+tx(x+w/2,y+h/2+17,b,k if f else c['s'],12,400,'middle')
    def ar(d,col=None): return f'<path d="{d}" fill="none" stroke="{col or c["k"]}" stroke-width="1.4" marker-end="url(#a)"/>'
    o=[f'<defs><marker id="a" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="8" markerHeight="8" orient="auto"><path d="M0 0L8 4L0 8Z" fill="{c["k"]}"/></marker></defs>',
    box(1,30,130,64,'STEP','入力の立体'),ar('M133 62H187'),box(190,30,190,64,'速いエンジン','倍精度と許容差で解く',c['k']),ar('M382 62H437'),box(440,30,200,64,'検査','閉じている・体積・読み直し'),ar('M642 62H697'),box(700,30,179,64,'STEP','確かめた結果',c['o']),
    ar('M285 96V147'),tx(295,126,'2 立体の演算で、答えが出ないとき',c['s'],12),box(190,150,190,64,'厳密なエンジン','位相を厳密に判定する',None,True),ar('M382 182H540V97'),
    ar('M600 96V182H697'),tx(610,126,'通らないとき',c['s'],12),box(700,150,179,64,'断り','解けない理由を返す')]
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 222" role="img" {F}>{"".join(o)}</svg>'
for m,c in T.items():
    open(f'{OUT}/numbers-ja-{m}.svg','w').write(numbers(c)); open(f'{OUT}/flow-ja-{m}.svg','w').write(flow(c))

EN={'正しく解けた丸め':'Fillets solved correctly','開発で使っていない部品、11,099 課題':'11,099 cases on unseen parts','ブール演算の速さ':'Boolean speed','Rhino 8 との比、検査込みの中央値':'vs Rhino 8, median, checks included','開発で使っていない部品':'Unseen parts','開発で使った部品':'Development parts','276 演算、50 回目の版':'276 operations, build 50','144 演算、54 回目の版':'144 operations, build 54','自由曲面 1.2x、部品どうし 1.0x（使っていない部品）':'Unseen: 1.2x freeform, 1.0x part to part','ブール演算の正しさ':'Boolean correctness','開発で使っていない部品、390 演算':'390 operations on unseen parts','正しい':'Correct','未判定':'Undecided','答えなし':'No answer','誤り':'Wrong',
'入力の立体':'input solids','速いエンジン':'Fast engine','倍精度と許容差で解く':'doubles and tolerances','検査':'Checks','閉じている・体積・読み直し':'closed, volume, re-read','確かめた結果':'checked result','2 立体の演算で、答えが出ないとき':'two solids, if unsolved','厳密なエンジン':'Exact engine','位相を厳密に判定する':'exact topology decisions','通らないとき':'if they fail','断り':'Refusal','解けない理由を返す':'with the reason'}
for m in T:
    for n in ('numbers','flow'):
        s=open(f'{OUT}/{n}-ja-{m}.svg').read(); s=re.sub(r'>([^<]+)</text>',lambda k:'>'+EN.get(k[1],k[1])+'</text>',s); assert not re.search('[ぁ-んァ-ン一-龥]',s),re.findall('[^<>]*[ぁ-んァ-ン一-龥][^<>]*',s); open(f'{OUT}/{n}-en-{m}.svg','w').write(s)
