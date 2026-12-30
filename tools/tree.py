#!/usr/bin/env python3
"""tree.py - the two progress pages of dashboard/tree/ from tree.json (the only file to edit by hand).

  python tools/tree.py            checks tree.json and writes graph.html and commands.html
  python tools/tree.py --check    checks tree.json, and that the two pages are up to date; writes nothing

graph.html     the parts of the kernel, what each needs, and the Rhino tools that wait for them
commands.html  the Rhino commands one by one: done / partial / none
How to keep them: dashboard/README.md. No dependencies.
"""
import collections
import functools
import html
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent.parent / "dashboard" / "tree"
D = json.loads((HERE / "tree.json").read_text(encoding="utf-8"))
RANK = {"done": 2, "partial": 1, "none": 0}
esc = html.escape


def check():
    """What is wrong with tree.json, one line each."""
    bad = []
    parts, cmds = {p["id"]: p for p in D["parts"]}, {c["name"]: c for c in D["commands"]}
    for kind, names in (("part", [p["id"] for p in D["parts"]]), ("command", [c["name"] for c in D["commands"]]),
                        ("command in tools", [c for t in D["tools"] for c in t["commands"]])):
        bad += [f"{kind} twice: {n}" for n, k in collections.Counter(names).items() if k > 1]
    for x in D["parts"] + D["commands"]:
        if x["status"] not in RANK:
            bad.append(f"{x['name']}: status is {x['status']!r}, not done / partial / none")
    for x in D["parts"] + D["tools"]:
        bad += [f"{x['name']}: needs {n!r}, which is no part" for n in x["needs"] if n not in parts]
    used = {c for t in D["tools"] for c in t["commands"]}
    bad += [f"in tools but not in commands: {c}" for c in used - set(cmds)] + [f"in no tool: {c}" for c in set(cmds) - used]
    cats, bases = {c["id"] for c in D["categories"]}, {b["id"] for b in D["bases"]}
    for c in D["commands"]:
        if c["category"] not in cats:
            bad.append(f"{c['name']}: no category {c['category']!r}")
        if c["status"] != "none" and (not c.get("have") or c.get("entry") not in ("command", "cpp", "exact")):
            bad.append(f"{c['name']}: {c['status']} needs `have` and `entry` (command / cpp / exact)")
        if c["status"] == "partial" and not c.get("lack"):
            bad.append(f"{c['name']}: partial needs `lack`")
        if c["status"] != "done" and c.get("base") not in bases:
            bad.append(f"{c['name']}: not done, needs `base` (one of `bases`)")
    if not bad:
        seen, way = set(), []
        def go(i):
            if i in way:
                bad.append("a circle: " + " -> ".join(way[way.index(i):] + [i])); return
            if i in seen:
                return
            way.append(i); [go(n) for n in parts[i]["needs"]]; way.pop(); seen.add(i)
        for i in parts:
            go(i)
        need = set()
        def take(i):
            if i not in need:
                need.add(i); [take(n) for n in parts[i]["needs"]]
        if not bad:
            [take(n) for t in D["tools"] for n in t["needs"]]
            bad += [f"{p['name']} ({i}): no tool needs it" for i, p in parts.items() if i not in need]
    return sorted(bad)


def fill(name, **v):
    page = (HERE / name).read_text(encoding="utf-8")
    for k, x in dict(v, COMMIT=D["base"]["commit"], DATE=D["base"]["date"]).items():
        page = page.replace("{{" + k + "}}", str(x))
    assert "{{" not in page, name
    return page


def kind(x):  # 2 done, 3 done with settings still missing, 1 partial, 0 none
    return "3" if x["status"] == "done" and x.get("lack") else str(RANK[x["status"]])


def graph():
    CMD = {c["name"]: (c["what"], str(RANK[c["status"]]), kind(c), c.get("lack", "")) for c in D["commands"]}
    N = {p["id"]: dict(id=p["id"], name=p["name"], s=RANK[p["status"]], d=list(p["needs"]), t=p["note"], tool=False) for p in D["parts"]}
    for q, t in enumerate(D["tools"]):
        N[f"t{q}"] = dict(id=f"t{q}", name=t["name"], c=t["commands"], d=list(t["needs"]), tool=True, n=[sum(CMD[x][1] == k for x in t["commands"]) for k in "210"], rest=sum(CMD[x][2] == "3" for x in t["commands"]))
    @functools.lru_cache(None)
    def up(i): s=set(); [s.update({d},up(d)) for d in N[i]["d"]]; return frozenset(s)
    @functools.lru_cache(None)
    def depth(i): return 1+max((depth(d) for d in N[i]["d"]),default=-1)
    for v in N.values():  # 遠回りで分かる前提は線を省く
        v["d"]=[d for d in v["d"] if not any(d in up(e) for e in v["d"] if e!=d)]
    ker=[v for v in N.values() if not v["tool"]]; tools=[v for v in N.values() if v["tool"]]
    assert not [v["id"] for v in ker if not any(v["id"] in up(t["id"]) for t in tools)]
    for v in ker:
        v["uses"]=[t["id"] for t in tools if v["id"] in up(t["id"])]
        v["cmds"]=sum(N[t]["n"][1]+N[t]["n"][2] for t in v["uses"]); v["ready"]=v["s"]<2 and all(N[d]["s"]==2 for d in v["d"])
    for v in tools:
        u=up(v["id"]); v["need"]=[sum(N[x]["s"]==k for x in u) for k in (2,1,0)]
    # 配置
    L=max(depth(v["id"]) for v in ker)+1; cols=[[v["id"] for v in ker if depth(v["id"])==k] for k in range(L)]+[[v["id"] for v in tools]]
    kids=collections.defaultdict(list); [kids[d].append(i) for i,v in N.items() for d in v["d"]]
    H=len(tools)*33; Y={}
    def place(c,last=False):
        g=H/len(c) if last else min(H/len(c),96); o=(H-g*len(c))/2
        for k,i in enumerate(c): Y[i]=o+g*(k+.5)
    for c in cols: place(c,c is cols[-1])
    for it in range(60):
        for c in (cols if it%2==0 else cols[::-1]):
            key=lambda i:(lambda a:sum(a)/len(a) if a else Y[i])([Y[x] for x in N[i]["d"]+kids[i]])
            c.sort(key=key); place(c,c is cols[-1])
    for c in cols[:-1]:  # 列の中で、つながる相手の高さへ寄せる
        for it in range(80):
            for i in c:
                a=[Y[x] for x in N[i]["d"]+kids[i]]; Y[i]+=.25*(sum(a)/len(a)-Y[i])
            for _ in range(40):
                for a,b in zip(c,c[1:]):
                    g=min(H*.93/len(c),88)-(Y[b]-Y[a])
                    if g>0: Y[a]-=g/2; Y[b]+=g/2
            o=max(0,24-Y[c[0]]); 
            for i in c: Y[i]+=o
    W,G,TW=140,26,232; top=44; X={i:k*(W+G)+6 for k,c in enumerate(cols) for i in c}; FW=X[tools[0]["id"]]+TW+6
    mxy=max(Y.values()); FH=max(H,mxy+24)+top+8
    S=[]
    for i,v in N.items():
        for d in v["d"]:
            x0,y0,x1,y1=X[d]+W,Y[d]+top,X[i],Y[i]+top; m=max(26,(x1-x0)*.45)
            S.append(f'<path class="e" data-a="{d}" data-b="{i}" d="M{x0:.0f} {y0:.0f}C{x0+m:.0f} {y0:.0f} {x1-m:.0f} {y1:.0f} {x1:.0f} {y1:.0f}"/>')
    def wrap(s,n=12):
        if len(s)<=n or s.startswith("NURBS"): return [s]
        cut=max((k for k in range(3,n+1) if s[k-1] in "のとをでに・" and len(s)-k<=n),default=n); return [s[:cut],s[cut:]]
    ST={2:"済み",1:"流用できる",0:"ない"}
    for v in ker:
        x,y=X[v["id"]],Y[v["id"]]+top; w=wrap(v["name"],9); S.append(f'<g class="n s{v["s"]}{" ready" if v["ready"] else ""}" data-id="{v["id"]}" tabindex="0" role="button" aria-label="{v["name"]}、{ST[v["s"]]}"><rect x="{x}" y="{y-19:.0f}" width="{W}" height="38"/>')
        mk={2:f'<path class="mk" d="M{x+9} {y:.0f}l4 5l8 -10"/>',1:f'<path class="hf" d="M{x+15} {y-6:.0f}a6 6 0 0 0 0 12z"/><circle class="mk" cx="{x+15}" cy="{y:.0f}" r="6"/>',0:f'<circle class="mk" cx="{x+15}" cy="{y:.0f}" r="6"/>'}[v["s"]]
        S.append(mk+"".join(f'<text x="{x+28}" y="{y+4.5+(k-(len(w)-1)/2)*14:.0f}">{esc(a)}</text>' for k,a in enumerate(w))+'</g>')
    for v in tools:
        x,y=X[v["id"]],Y[v["id"]]+top; a,b,c=v["n"]; t=a+b+c; r=v["rest"]; bw=50; p=x+TW-bw-10; q=[bw*k/t for k in v["n"]]
        S.append(f'<g class="n tool" data-id="{v["id"]}" tabindex="0" role="button" aria-label="{v["name"]}、できる {a}（うち足りない設定あり {r}）、一部 {b}、ない {c}"><rect x="{x}" y="{y-15:.0f}" width="{TW}" height="30"/><text x="{x+10}" y="{y+4.5:.0f}">{esc(v["name"])}</text><rect class="q0" x="{p}" y="{y-5:.0f}" width="{bw}" height="10"/><rect class="q1" x="{p}" y="{y-5:.0f}" width="{q[0]+q[1]:.1f}" height="10"/><rect class="q3" x="{p}" y="{y-5:.0f}" width="{q[0]:.1f}" height="10"/><rect class="q2" x="{p}" y="{y-5:.0f}" width="{q[0]-bw*r/t:.1f}" height="10"/></g>')
    S.append(f'<text class="h" x="6" y="16">カーネルの部品（左ほど土台）</text><text class="h" x="{X[tools[0]["id"]]}" y="16">Rhino のツール</text>')
    svg=f'<svg viewBox="0 0 {FW} {FH:.0f}" role="group" aria-label="カーネルの部品から Rhino のツールへの依存グラフ">{"".join(S)}</svg>'
    chip=lambda i:f'<button class="chip s{N[i]["s"]}" data-go="{i}">{N[i]["name"]}</button>'
    rk=sorted([v for v in ker if v["s"]<2],key=lambda v:(-v["cmds"],-v["s"]))
    rank=lambda a:"".join(f'<li>{chip(v["id"])}<span class="rb"><i style="width:{v["cmds"]/max(1,rk[0]["cmds"])*100:.0f}%"></i></span><b>{v["cmds"]}</b></li>' for v in a)
    rows="".join(f'<tr><th><button class="lk" data-go="{v["id"]}">{v["name"]}</button><small>{len(v["c"])} 個：{"、".join(v["c"][:3])}{" など" if len(v["c"])>3 else ""}</small></th><td><span class="meter">{"".join(f"<i class=m{k}></i>"*v["need"][2-k] for k in (2,1,0))}</span><small>済み {v["need"][0]}・流用 {v["need"][1]}・ない {v["need"][2]}</small></td><td>{"".join(chip(x["id"]) for x in ker if x["s"]<2 and x["id"] in up(v["id"])) or "部品はそろっている"}</td></tr>' for v in sorted(tools,key=lambda v:(v["need"][2]*2+v["need"][1],v["need"][2])))
    cnt=collections.Counter(v["s"] for v in ker); full=[v for v in tools if v["need"][1]+v["need"][2]==0]
    data={i:dict(n=v["name"],d=v["d"],s=v.get("s"),t=v.get("t"),c=[[x,CMD[x][0],int(CMD[x][2]),CMD[x][3]] for x in v.get("c",[])],r=v.get("ready",False)) for i,v in N.items()}
    rd = [v for v in rk if v["ready"]]
    lk = sorted([(sum(bool(CMD[x][3]) for x in v["c"]), v) for v in tools if any(CMD[x][3] for x in v["c"])], key=lambda p: -p[0])
    left = "".join(f'<tr><th><button class="lk" data-go="{v["id"]}">{v["name"]}</button><small>{len(v["c"])} 個のうち {n} 個</small></th><td colspan="2"><dl class="left">{"".join(f'<div><dt class="k{CMD[x][2]}">{x}</dt><dd>{esc(CMD[x][3])}</dd></div>' for x in v["c"] if CMD[x][3])}</dl></td></tr>' for n, v in lk)
    many = collections.Counter(c[2] for c in CMD.values())
    return fill("graph.template.html", KN=len(ker), K2=cnt[2], K1=cnt[1], K0=cnt[0], TN=len(tools), CN=len(CMD), FULL=len(full), SVG=svg, RANK=rank(rk[:12]), READY=rank(rd), ROWS=rows, LEFT=left, C2=many["2"], C3=many["3"], C1=many["1"], C0=many["0"], CL=many["3"] + many["1"], DATA=json.dumps(data, ensure_ascii=False))


def commands():
    rows = [(c["id"], c["name"], c["about"], [[x["name"], x["what"], kind(x), x.get("base", ""), x.get("have", ""), x.get("lack", "")] for x in D["commands"] if x["category"] == c["id"]]) for c in D["categories"]]
    ROW = {x["name"]: x for x in D["commands"]}
    FOUND = {b["id"]: (b["name"], b["about"]) for b in D["bases"]}
    EXCL = [(x["name"], x["why"], " ".join(x["commands"])) for x in D["excluded"]]
    url = lambda n: "https://docs.mcneel.com/rhino/8/help/en-us/commands/" + ROW[n].get("help", n.lower() + ".htm")
    gate = lambda n, *_: {"command": "コマンド", "cpp": "C++ から", "exact": "厳密エンジンだけ"}[ROW[n]["entry"]]
    LAB = {"2": "できる", "3": "できる・足りない設定あり", "1": "一部", "0": "ない"}
    al = [i for r in rows for i in r[3]]; tot = collections.Counter(i[2] for i in al)
    exact = sum(1 for x in D["commands"] if x["status"] == "partial" and x["entry"] == "exact")
    def cells(items): return "".join(f'<a class="c s{i[2]}" href="#{i[0]}" title="{i[0]}：{esc(i[1])}（{LAB[i[2]]}）" aria-label="{i[0]} {LAB[i[2]]}"></a>' for i in sorted(items,key=lambda i:"2310".index(i[2])))
    m="".join(f'<div class="mr"><a class="mt" href="#cat-{k.lower()}"><b>{k}</b>{t}</a><div class="cs">{cells(it)}</div><div class="mn"><span>できる {sum(i[2] in "23" for i in it)}</span><span>設定残り {sum(i[2]=="3" for i in it)}</span><span>一部 {sum(i[2]=="1" for i in it)}</span><span>ない {sum(i[2]=="0" for i in it)}</span></div></div>' for k,t,d,it in rows)
    fc={f:[i for i in al if i[3]==f and i[2] in "01"] for f in FOUND}; order=sorted([f for f in FOUND if fc[f]],key=lambda f:-len(fc[f])); mx=max([1]+[len(v) for v in fc.values()])
    fb="".join(f'<div class="fr"><div><h3>{FOUND[f][0]}</h3><p>{FOUND[f][1]}</p></div><div class="fbar"><div class="bar" style="width:{len(fc[f])/mx*100:.1f}%"><i style="flex:{sum(i[2]=="1" for i in fc[f])}" class="b1"></i><i style="flex:{sum(i[2]=="0" for i in fc[f])}" class="b0"></i></div><span>{len(fc[f])} 個</span></div><p class="ex">{"、".join(i[0] for i in fc[f][:5])}{" など" if len(fc[f])>5 else ""}</p></div>' for f in order)
    def sec(k,t,d,it):
        o=f'<section class="cat" id="cat-{k.lower()}"><header><b>{k}</b><div><h2>{t}</h2><p>{d}</p></div></header>'
        a=[i for i in it if i[2]=="0"]
        if a: o+=f'<div class="g g0"><h3><span class="pill s0">ない</span>{len(a)} 個</h3><ul class="tiles">'+"".join(f'<li id="{i[0]}"><a href="{url(i[0])}">{i[0]}</a><span>{esc(i[1])}</span></li>' for i in a)+'</ul></div>'
        a=[i for i in it if i[2]=="1"]
        if a: o+=f'<div class="g g1"><h3><span class="pill s1">一部</span>{len(a)} 個</h3><div class="part">'+"".join(f'<article id="{i[0]}"><div><a href="{url(i[0])}">{i[0]}</a><span>{esc(i[1])}</span><em>{gate(i[0],1,i[4])}</em></div><p><b>できる範囲</b>{esc(i[4])}</p><p class="lack"><b>足りないもの</b>{esc(i[5])}</p></article>' for i in a)+'</div></div>'
        a=[i for i in it if i[2]=="3"]
        if a: o+=f'<div class="g g3"><h3><span class="pill s3">できる・足りない設定あり</span>{len(a)} 個</h3><div class="part">'+"".join(f'<article id="{i[0]}"><div><a href="{url(i[0])}">{i[0]}</a><span>{esc(i[1])}</span><em>{gate(i[0],2,i[4])}</em></div><p><b>できる範囲</b>{esc(i[4])}</p><p class="lack"><b>足りない設定</b>{esc(i[5])}</p></article>' for i in a)+'</div></div>'
        a=[i for i in it if i[2]=="2"]
        if a: o+=f'<div class="g g2"><h3><span class="pill s2">全部できる</span>{len(a)} 個</h3><ul class="tiles">'+"".join(f'<li id="{i[0]}"><a href="{url(i[0])}">{i[0]}</a><span>{esc(i[1])}</span><small>{gate(i[0],2,i[4])}：{esc(i[4])}</small></li>' for i in a)+'</ul></div>'
        return o+'</section>'
    S="".join(sec(*r) for r in rows)
    X="".join(f'<details><summary>{t}（{len(s.split())} 個）</summary><p>{d}</p><p class="mono">{" ".join(s.split())}</p></details>' for t,d,s in EXCL)
    return fill("commands.template.html", N=len(al), OK=tot["2"] + tot["3"], FULL=tot["2"], REST=tot["3"], LACK=tot["3"] + tot["1"], PART=tot["1"], NO=tot["0"], EXACT=exact, MAP=m, FOUND=fb, SECS=S, EXCL=X)


def main():
    bad = check()
    if bad:
        print("tree.json:\n  " + "\n  ".join(bad)); return 1
    old = []
    for name, page in (("graph.html", graph()), ("commands.html", commands())):
        f = HERE / name
        if f.exists() and f.read_text(encoding="utf-8") == page:
            continue
        old.append(name)
        if "--check" not in sys.argv:
            f.write_text(page, encoding="utf-8", newline="\n")
    n = lambda l: "done {done}, partial {partial}, none {none}".format(**{k: sum(x["status"] == k for x in l) for k in RANK})
    print(f"parts: {n(D['parts'])}\ncommands: {n(D['commands'])}")
    print(("out of date: " if "--check" in sys.argv else "written: ") + ", ".join(old) if old else "the pages are up to date")
    return 1 if old and "--check" in sys.argv else 0


if __name__ == "__main__":
    sys.exit(main())
