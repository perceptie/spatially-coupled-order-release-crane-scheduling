"""Render the eleven quantitative figures from the accompanying anonymous records.
Use Python 3.10+, NumPy and Matplotlib. Pass a space-separated selection of print
numbers to draw a subset. S1 takes the printed dimensions from Table S2.
"""
from pathlib import Path
import bisect
import json
import statistics as st
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import font_manager
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data"
OUT = ROOT / "figures_rebuilt"
OUT.mkdir(exist_ok=True)
W = 143.4
pr, beam, base, cap, gate, promo, beam1, beam3 = (
    "PR", "LEGACY_BEAM", "CSCO", "CSCO_CAP50", "CSCO+", "CSCO++", "CSCO_PGB+", "CSCO_PGB++")
policies = [pr, beam, base, cap, beam1, gate, beam3, promo]
short = dict(zip(policies, ["PR", "Legacy beam", "CSCO", "CAP50", "PGB+", "CSCO+", "PGB++", "CSCO++"]))
seeds = [17,42,73,101,202,303,404,505]
day = 86400000000

def read(name):
    return json.loads((DATA / (name+".json")).read_text(encoding="utf8"))
def exact(name):
    return read("panel_e_exact_bounds/"+name)
abc = read("panels_abc_sanitized")["records"]
A = {(r["policy"],r["seed"]): r["metrics"] for r in abc if r["panel"]=="runs_panel_a" and r["certified"]}
B = {r["policy"]: r["metrics"] for r in abc if r["panel"]=="runs_panel_b"}
C = {(r["scenario"][:2],r["policy"],r["seed"]): r["metrics"] for r in abc if r["panel"]=="runs_panel_c" and r["certified"]}
LB = exact("tight_physical_lower_bounds")
floors = np.array([b["bound"]["microseconds"]/day for b in LB["L6_stages"]])
def nodes(m):
    return np.array([m["node_time_us"]["N"+str(i)]/day for i in range(1,9)])
def end(m):
    return nodes(m)[-1]
def series(p):
    return [A[p,i] for i in seeds if (p,i) in A]
def early(m,j):
    one, = (e for e in m["long_dwell_entries"] if e["batch"]==j and e["req_dwell_d"]==60)
    return one["first_entry_d"],one["carry_start_d"]


ink,blue,teal,clay,purple="#182E48","#3065A0","#00796F","#BC4D25","#705193"
grey,edge,grid,pale,white="#51667C","#90A5B8","#D6E0E7","#EEF3F6","#FFFFFF"
mint,sky,warm="#C5E9E1","#CBDEF3","#F9E2D5"
R={(r["policy"],r["seed"]):r for r in read("residence")["records"]}
colour=dict(zip(policies,[grey,"#9C642C",blue,clay,"#438783",teal,"#8B73AA",purple]))
marker=dict(zip(policies,["x","^","o","s","v","o","^","D"]))

def delta(m,ref,j=8):
    k="N"+str(j)
    return (m["node_time_us"][k]-ref["node_time_us"][k])/day

fonts={f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({
 "font.family":"Arial" if "Arial" in fonts else "DejaVu Sans", "font.size":7.75,
 "axes.spines.top":False,"axes.spines.right":False,"axes.labelsize":7.8,
 "axes.labelcolor":ink,"axes.edgecolor":edge,"axes.linewidth":.6,"axes.labelpad":2.2,
 "xtick.labelsize":7.35,"ytick.labelsize":7.35,"xtick.color":ink,"ytick.color":ink,
 "xtick.major.width":.57,"ytick.major.width":.57,"xtick.major.size":2.1,"ytick.major.size":2.1,
 "xtick.major.pad":2.3,"ytick.major.pad":2.3,"axes.axisbelow":True,"axes.unicode_minus":True,
 "mathtext.fontset":"dejavusans","text.color":ink,"pdf.fonttype":42,"pdf.compression":9,
 "legend.fontsize":7.55,"legend.frameon":False,"savefig.facecolor":"white",
 "path.simplify":False,"lines.solid_capstyle":"round","lines.dash_capstyle":"butt"})
def canvas(h):
    fig=plt.figure(figsize=(W/25.4,h/25.4))
    fig.mm=h
    return fig
def words(f,x,y,text,sz=7.75,c=ink,bold=False,ha="left"):
    return f.text(x/W,1-y/f.mm,text,ha=ha,va="center",color=c,weight="bold" if bold else "normal",fontsize=sz)
def head(f,x,y,letter,title):
    words(f,x,y,letter,9,bold=True)
    words(f,x+4.6,y,title,8.25,bold=True)
def mark(f,x,y,m,c,ms=4,fc=None,lw=.85):
    f.add_artist(Line2D([x/W],[1-y/f.mm],ls="none",transform=f.transFigure,marker=m,
                  mec=c,mfc=fc if fc else c,ms=ms,mew=lw))
def segment(f,x,y,x2,y2,c=grey,lw=.6,ls="-"):
    f.add_artist(Line2D([x/W,x2/W],[1-y/f.mm,1-y2/f.mm],lw=lw,ls=ls,color=c,transform=f.transFigure))
def axes(f,x,y,w,h,g=None):
    ax=f.add_axes([x/W,1-(y+h)/f.mm,w/W,h/f.mm])
    if g:ax.grid(axis=g,lw=.43,color=grid)
    return ax
def strip(ax,labels,show=True,split=True,rules=True):
    ax.set(ylim=(len(labels)-.5,-.5),yticks=np.arange(len(labels)),yticklabels=labels if show else [])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=4.1)
    if rules:
        for j in range(len(labels)):
            ax.axhline(j,c=pale,lw=.55,zorder=-1)
    if split:ax.axhline(4.5,color=edge,lw=.58,ls=(0,(3,3)))
def save(f,name):
    f.savefig(OUT/(name+".pdf"),metadata=dict(Creator=None,Producer=None,ModDate=None,CreationDate=None))
    f.savefig(OUT/(name+".png"),dpi=300,metadata={"Software":None})
    plt.close(f)

def fig04():
    f=canvas(64)
    head(f,1,3.1,"a","Programme bounds")
    head(f,66.6,3.1,"b","Mean margin above the stage bound")
    left=axes(f,9.2,11.3,51,41,"x")
    strip(left,["L"+str(i) for i in range(7)],split=False,rules=False)
    left.axhline(2.5,color=edge,ls=(0,(3,3)),lw=.68)
    left.set(xlim=(150,435),xticks=[150,225,300,375],xlabel="Lower bound (days)")
    for i in range(7):
        v=LB["levels"]["L"+str(i)]["microseconds"]/day
        col=blue if i<3 else teal
        left.plot(v,i,"s" if i<3 else "o",ms=3.95,mec=col,mfc=col if i in (2,6) else white,mew=1)
        left.text(v+8,i,f"{v:.2f}",color=col,va="center",size=7.25,weight="bold" if i in (2,6) else "normal")
    right=axes(f,75.5,14,64.7,38.3,"y")
    grip=[(base,blue,"-","o",white),(cap,clay,(0,(3.6,2.1)),"s",clay),
          (gate,teal,(0,(5,1.5,1.2,1.5)),"o",teal)]
    for j,(p,c,ls,t,fc) in enumerate(grip):
        v=np.mean([nodes(m)-floors for m in series(p)],axis=0)
        right.plot(range(1,9),v,c=c,lw=1.16,ls=ls)
        right.plot(8,v[-1],t,ms=3.65,mfc=fc,mec=c,mew=.9)
        ll=[75.9,97.8,120.6][j]
        segment(f,ll,9,ll+6.4,9,c,1.02,ls)
        mark(f,ll+3.2,9,t,c,3.35,fc)
        words(f,ll+7.8,9,short[p],7.45)
    right.set(xlim=(.9,8.27),xticks=range(1,9),ylim=(-2,61.5),yticks=[0,15,30,45,60],
              xlabel="Configuration",ylabel="Days")
    save(f,"fig04_bounds")

def fig05():
    f=canvas(69)
    head(f,1,3.15,"a","Paired differences")
    head(f,94.75,3.15,"b","Excluded intervals")
    for x,p in [(36.5,cap),(66.3,gate)]:
        mark(f,x,3.15,marker[p],colour[p],3.65)
        words(f,x+2.35,3.15,short[p]+" − CSCO",7.55)
    specs=[("Total occupancy","Block-days",10.35,25.9,(-2280,175),[-2000,-1000,0]),
           ("Early dwell","Block-days",40.1,24,(-1225,625),[-1000,0,500]),
           ("Last changeover","Shift (days)",68.0,23.4,(-18,18),[-15,0,15])]
    words(f,4.98,14.6,"Seed",7.6,bold=True,ha="center")
    for j,(name,xlab,x,w,lim,ticks) in enumerate(specs):
        words(f,x+w/2,14.6,name,7.75,bold=True,ha="center")
        ax=axes(f,x,18.25,w,39.4)
        strip(ax,seeds,j==0)
        ax.axvline(0,c=grey,lw=.68)
        ax.set(xlim=lim,xticks=ticks,xlabel=xlab)
        for i,s in enumerate(seeds):
            for p,dy in ((cap,-.174),(gate,.174)):
                v=[(R[p,s][k]-R[base,s][k])/day for k in ("wip","overlap")]
                v.append(delta(A[p,s],A[base,s]))
                assert lim[0]<v[j]<lim[1]
                ax.plot(v[j],i+dy,marker[p],color=colour[p],ms=4.58,mec=white,mew=.46)
                if p==gate and ((j==2 and s==73) or (j==1 and s==202)):
                    ax.annotate(f"{v[j]:+.2f}".replace("-","−"),(v[j],i+dy),
                                xytext=(-3.8,0),textcoords="offset points",ha="right",va="center",
                                color=ink,fontsize=7.05)
    # The right-hand comparisons exchange target lengths, not absolute dates.
    bounds={(r["policy"],r["seed"]):r["stages"] for r in read("changeover_bounds")["records"]}
    for y,label in [(7.4,"State"),(11.2,"Target"),(15.0,"Stage")]:
        words(f,103.98,y,label,7.15,grey,ha="right")
    for x,p,q in [(106.15,cap,gate),(125.45,gate,cap)]:
        width=16.48
        for y,arm in [(7.4,p),(11.2,q)]:
            words(f,x+width/2,y,short[arm],7.33,ink,True,ha="center")
        ax=axes(f,x,18.25,width,39.4)
        strip(ax,seeds,False,True,False)
        ax.set(xlim=(5.5,8.5),xticks=[])
        ax.spines[:].set_visible(False)
        for b in [6,7,8]:
            words(f,x+width*(b-5.5)/3,15.0,str(b),7.35,grey,ha="center")
        for row in np.arange(.5,7.5,1):
            if row!=4.5:ax.axhline(row,c=pale,lw=.47)
        hits=dwell=0
        for i,s in enumerate(seeds):
            times=A[q,s]["node_time_us"]
            for b,stage in enumerate(bounds[p,s],1):
                if b==1:continue
                interval=times[f"N{b}"]-times[f"N{b-1}"]
                fail=stage["lower"]>interval
                fail0=stage["lower_dwell"]>interval
                hits+=fail
                dwell+=fail0
                assert not fail0 or fail
                if b<6:
                    assert not fail
                    continue
                if fail:
                    ax.plot(b,i,"D" if fail0 else "o",ms=5.45 if fail0 else 4.85,mew=.38,color=ink)
                else:
                    ax.plot(b,i,"o",ms=3.78,mew=.63,mec=edge,mfc=white)
        assert (hits,dwell)==((13,2) if p==cap else (3,1))
        words(f,x+width/2,60.95,f"{hits}/56",7.9,ink,True,ha="center")
    words(f,124.04,65.95,"None in stages 2–5",7.35,grey,ha="center")
    save(f,"fig05_release")

def fig06():
    f=canvas(66)
    head(f,1,3.2,"a","Search under fixed release")
    head(f,73.4,3.2,"b","Entry lead at fixed origins")
    for x,p,txt in [(20,gate,"Mode 1"),(42,promo,"Mode 3")]:
        mark(f,x,9.15,marker[p],colour[p],3.7)
        words(f,x+2.8,9.15,txt,7.6)
    ax=axes(f,14,14,54,38.4,'y')
    ax.axhline(0,lw=.76,color=grey)
    ax.axvline(4.5,color=edge,ls=(0,(3,3)),lw=.55)
    for i,s in enumerate(seeds):
        for p,q,pos in ((gate,beam1,-.16),(promo,beam3,.16)):
            if (p,s) in A and (q,s) in A:
                v=delta(A[p,s],A[q,s])
                ax.plot(i+pos,v,marker[p],color=colour[p],ms=4.3,mew=.52)
            else:
                ax.plot(i+pos,1.069,'x',transform=ax.get_xaxis_transform(),color=purple,ms=4.1,mew=.82,clip_on=False)
    ax.set(xlim=(-.54,7.54),xticks=range(8),xticklabels=seeds,ylim=(-11,13.5),yticks=[-10,-5,0,5,10],
           ylabel="Search on − off (days)")
    words(f,41,61.6,"Seed",7.8,ha="center")
    ax=axes(f,86,14,39,38.4,"y")
    x=[5,7,10,14,20]
    ax.plot(x,[end(B[f"CSCO+_L{n:02d}"]) for n in x],color=teal,marker="o",ms=3.9,lw=1.04,mew=.5)
    for key,n,c,style in [(base,"Original",blue,"-."),("CSCO+_Linf","Open",teal,"--")]:
        v=end(B[key])
        ax.axhline(v,c=c,lw=.95,ls=style)
        ax.text(21.7,v,n,color=c,va="center",size=7.4)
    ax.set(xlim=(4,21),xticks=x,ylim=(418,428),yticks=range(418,429,2),xlabel="Lead (days)",ylabel="Final changeover (day)")
    save(f,"fig06_search")

def fig07():
    f=canvas(90)
    head(f,1,3.1,"a","Local gap (seconds)")
    ax=axes(f,24.5,12,117,18.6)
    ax.set(xlim=(-.5,11.5),ylim=(2.5,-.5),xticks=range(12),xticklabels=[f"P{n}" for n in range(1,13)],
           yticks=[0,1,2],yticklabels=["Full motion","Restricted","Retimed"])
    ax.xaxis.tick_top()
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    full=exact("exact_results")["cases"]
    part=exact("restricted_endpoints")
    improved={it["pool"]:it for it in part["timing_refinements"] if it["audit_passed"]}
    closed=set()
    for j in range(3):
        for i,r in enumerate(full):
            if j<2:
                case=part["cases"][i] if j else r
                assert case["pool"]==r["pool"]
                times=[q["J0_us"] if j else q["cost_us"][0] for q in case["runs"] if q["audit_passed"]]
            elif i+1 in improved:times=[improved[i+1]["J0_us"]]
            else:continue
            gap=(min(times)-r["physical_lb0_us"])/1e6 if times else None
            ax.add_patch(Rectangle((i-.5,j-.5),1,1,fc=pale if gap is None else (warm if gap else mint),ec=white,lw=.85))
            if gap is None:ax.plot(i,j,"x",ms=4.2,color=grey,mew=.93)
            elif gap:ax.text(i,j,f"{gap:.3f}" if gap%1 else f"{gap:.0f}",ha="center",va="center",size=7.4)
            else:
                ax.plot(i,j,"o",ms=4.76,mew=.98,mfc=white if i in closed else teal,mec=teal)
                closed.add(i)
        assert len(closed)==(6,10,12)[j]
    for x,txt,m,c,fc,ms in [(67.4,"First match","o",teal,teal,4.2),
                                  (93.4,"Also matched","o",teal,white,4.2),
                                  (121.8,"No witness","x",grey,grey,4.2)]:
        mark(f,x,3.1,m,c,ms,fc)
        words(f,x+2.6,3.1,txt,7.25)
    head(f,1,37,"b","Fixed sites")
    head(f,74,37,"c","New sites")
    for x,m,t,c,fc,ms in [(44.6,"o","Accepted",teal,teal,3.3),(69.8,"x","Rejected",clay,clay,3.55),
                        (92.4,"o","≥99% of limit",grey,white,5.45)]:
        mark(f,x,43,m,c,ms,fc,.77)
        words(f,x+2.55,43,t,7.35)
    sizes=[4,5,6,8,10,12]
    nf=exact("scaling_pool_new_footprints")["new_footprints_by_pool"]
    cases=exact("scaling_results")["cases"]
    for g in (0,1):
        ax=axes(f,14.5+72.2*g,47.5,54.2,31,"y")
        ax.set_yscale("log")
        ax.minorticks_off()
        centres=[1.5,4.8,8.45,14.15,18.6,21.88]
        ax.set(xlim=(-.7,23.15),xticks=centres,xticklabels=sizes,ylim=(.09,205),yticks=[.1,1,10,100],
               yticklabels=["0.1","1","10","100"],xlabel="Lifts in pool",ylabel="Solve time (s)")
        for j,n in enumerate(sizes):
            rows=[c for i,c in enumerate(cases,1) if c["N"]==n and int(nf[f"pool_{i:02d}"]>0)==g]
            for k,case in enumerate(rows):
                run,=case["runs"]
                val=run["solve_time_s"]
                ok=run["audit_passed"]
                x=centres[j]+(k-(len(rows)-1)*.5)
                if val>=.99*run["time_limit_s"]:
                    ax.plot(x,val,"o",mec=grey,mew=.58,mfc="none",ms=5.05)
                ax.plot(x,val,"o" if ok else "x",color=teal if ok else clay,ms=2.54 if ok else 2.8,mew=.69)
    save(f,"fig07_benchmarks")

def fig08():
    f=canvas(94)
    head(f,.8,3.2,"a","Disrupted finish, CSCO++ − CSCO (days)")
    head(f,.8,51.6,"b","Change from nominal (days)")
    for p,x in [(base,94),(promo,116)]:
        mark(f,x,51.6,marker[p],colour[p],3.55,white if p==base else purple)
        words(f,x+2.6,51.6,short[p],7.5)
    for j,(sc,text) in enumerate(zip(("S1","S2","S3"),("Outage","Material delay","Compound"))):
        x=11.3+44.4*j
        words(f,x+19.65,10,sc+"   "+text,7.8,bold=True,ha="center")
        for row in (0,1):
            ax=axes(f,x,[13.7,57][row],39.3,29.85)
            strip(ax,seeds,not j)
            ax.set(xlim=(-8.15,8.15) if row else (-22,2),
                   xticks=[-8,-4,0,4,8] if row else [-20,-15,-10,-5,0])
            ax.axvline(0,c=grey,lw=.69)
            for i,s in enumerate(seeds):
                if row==0:
                    val=delta(C[sc,promo,s],C[sc,base,s])
                    assert -22<val<0
                    ax.plot(val,i,"D",ms=3.8,mew=.51,c=purple)
                else:
                    for p,offset in ((base,-.223),(promo,.223)):
                        if (p,s) not in A:continue
                        val=delta(C[sc,p,s],A[p,s])
                        assert abs(val)<8
                        ax.plot(val,i+offset,marker[p],ms=3.36 if p==base else 3.02,
                                mfc=white if p==base else purple,mec=colour[p],mew=.84 if p==base else .37)
    save(f,"fig08_disruptions")

def fig09():
    f=canvas(106)
    rr=[r for r in read("panel_d_transfer_summary")["topo_records"] if r["group"]=="multi_topo_14x3"]
    order=sorted({r["topology"] for r in rr})
    arms=["LEGACY_FULL","CSCO","CSCO-Cascade","CSCO+-Cascade","CSCO+-Cascade-Adapt50"]
    ix={(r["topology"],r["seed"],r["arm"]):r for r in rr if r["certified"]}
    occ={(r["topology"],r["seed"],r["arm"]):r for r in read("horizon_wip")}
    head(f,.9,3.1,"a","Completed runs")
    head(f,58.2,3.1,"b","Δ occupancy (block-days)")
    head(f,110,3.1,"c","Δ finish (days)")
    for x,txt,fc,c in [(63.4,"Target",white,teal),(84.3,"All sites",teal,teal)]:
        mark(f,x,9.1,"o",c,3.5,fc)
        words(f,x+2.5,9.1,txt,7.45)
    y,h=13.2,82
    matrix=axes(f,15.8,y,40.1,h)
    matrix.set(xlim=(-.5,4.5),ylim=(13.5,-.5),xticks=range(5),
               xticklabels=["LF","CS","Cas","Cas+","Ad50"],yticks=range(14),
               yticklabels=["C"+str(i) for i in range(1,15)])
    matrix.tick_params(length=0,pad=3.1)
    matrix.xaxis.tick_top()
    matrix.spines[:].set_visible(False)
    words(f,2.8,9.1,"K",7.65,bold=True,ha="center")
    xax=axes(f,61.3,y,44.7,h)
    yax=axes(f,113,y,26.3,h)
    xax.set(xlim=(-45.5,12.5),xticks=[-40,-20,0,10])
    yax.set(xlim=(-1,1),xticks=[-1,0,1])
    for ax in (xax,yax):
        strip(ax,range(14),False,False,False)
        ax.axvline(0,c=ink,lw=.72,zorder=1)
    for k in (3,4,5,6):
        indices=[i for i,n in enumerate(order) if n.startswith("K"+str(k)+"_")]
        words(f,2.8,y+(np.mean(indices)+.5)*h/14,str(k),7.8,grey,True,"center")
        if k!=6:segment(f,.6,y+(indices[-1]+1)*h/14,140.4,y+(indices[-1]+1)*h/14,edge,.52)
    npaired=0
    totals=[0]*5
    for j,n in enumerate(order):
        for k,p in enumerate(arms):
            num=sum((n,s,p) in ix for s in (42,101,202))
            totals[k]+=num
            matrix.add_patch(Rectangle((k-.5,j-.5),1,1,fc=(pale,"#AFD5D1","#5CA6A0",teal)[num],ec=white,lw=.82))
            matrix.text(k,j,str(num),ha="center",va="center",color=ink if num<3 else white,size=7.6)
        for ax in (xax,yax):
            if j not in (0,6,9,13):ax.axhline(j+.5,c=grid,lw=.47)
            if j in (4,6):ax.axhspan(j-.48,j+.48,fc=pale,zorder=.5)
        for s,offset in [(42,-.318),(101,0),(202,.318)]:
            a,b=(n,s,arms[3]),(n,s,arms[2])
            if a not in ix or b not in ix:
                assert j in (4,6)
                continue
            npaired+=1
            lo,hi=[occ[a][key]-occ[b][key] for key in ("total_days","closed_days")]
            tm=ix[a]["completion_days"]-ix[b]["completion_days"]
            assert -45.5<lo<hi<12.5 and abs(tm)<1
            pos=j+offset
            xax.plot([lo,hi],[pos,pos],lw=.68,c=edge)
            for v,fc in ((lo,teal),(hi,white)):
                xax.plot(v,pos,"o",ms=3.25,mew=.77,mfc=fc,mec=teal)
            yax.plot(tm,pos,"o",ms=3.38,mew=.4,mfc=blue,mec=blue)
    assert npaired==36 and totals==[30,24,39,39,42]
    for k,v in enumerate(totals):words(f,15.8+(k+.5)*40.1/5,99.2,str(v),7.7,ink,True,"center")
    words(f,.55,99.2,"Total",7.7,ink,True)
    save(f,"fig09_layouts")

def figS1():
    f=canvas(87)
    head(f,1,3,"a","Assembly sites and basin (m)")
    for x,c,s in [(74,teal,"Yard 1"),(94,blue,"Yard 2"),(114,clay,"Crane 3 reach")]:
        segment(f,x,3,x+5,3,c,1.15,"--" if c==clay else "-")
        words(f,x+6,3,s,7.4)
    boxes=[(0,1.482,2,46.64),(1.482,10.582,2,18.984),(10.582,536.976,2,46.64),
           (646.976,861.22,2,46.64),(1.482,10.582,41.729,46.64),(527.823,830.01,64.571,170.571)]
    def site(ax,xlim,ylim,reach=True):
        ax.set(xlim=xlim,ylim=ylim,aspect="equal")
        ax.spines[:].set_visible(False)
        ax.add_patch(Rectangle((4,64.571),504,106,ec=grey,fc="#E4EBF1",lw=.5))
        for k,(a,b,c,d) in enumerate(boxes):
            ax.add_patch(Rectangle((a,c),b-a,d-c,fc=mint if k!=5 else sky,ec=teal if k!=5 else blue,lw=.69))
        if reach:
            ax.add_patch(Rectangle((508,64),413,107,fill=False,lw=.99,ls=(0,(4,2)),ec=clay))
        ax.add_patch(Rectangle((0,0),921,171,fill=False,lw=.57,ec=grey,zorder=.1))
    a=axes(f,10,7,130.3,25.45)
    site(a,(-8,929),(-6,177))
    a.set(xticks=[0,150,300,450,600,750,921],yticks=[0,80,171])
    for x,y,s in [(255,118,"Building basin"),(265,24,"R3"),(751,24,"R4"),(680,118,"R6")]:
        a.text(x,y,s,size=7.5,ha="center",va="center")
    for xx,m in zip((0,500,921),("o","s","D")):
        a.plot(xx,76,m,mec=white,mew=.56,mfc=ink,ms=4.45,clip_on=False)
    a.add_patch(Rectangle((-3,-2),69,53,fc="none",ec=ink,lw=.82))
    head(f,.9,43,"b","West end of Yard 1")
    head(f,64,43,"c","Reach of Crane 3")
    b=axes(f,9.7,48,46.2,35)
    site(b,(-1,65),(-2,48),False)
    b.set_axis_off()
    for xx,yy,txt in [(5.9,10,"R2"),(34,22,"R3")]:
        b.text(xx,yy,txt,ha="center",va="center",size=7.45)
    b.annotate("R1",xy=(.74,29),xytext=(-10,29),ha="center",va="center",size=7.5,
               arrowprops=dict(arrowstyle="-",color=ink,lw=.6))
    b.annotate("R5",xy=(6,44),xytext=(27,41),ha="center",va="center",size=7.5,
               arrowprops=dict(arrowstyle="-",color=ink,lw=.6))
    c=axes(f,64,48,76,35)
    site(c,(471,921),(-2,208))
    c.set_axis_off()
    c.text(710,193,"Yard 2 entries only",ha="center",va="center",size=7.65,color=clay)
    for xx,yy,txt in [(670,116,"R6"),(745,24,"R4")]:
        c.text(xx,yy,txt,ha="center",va="center",size=7.6)
    for ax,x,y,w,off in [(b,39,8,20,4.3),(c,542,16,100,17.5)]:
        ax.plot([x,x+w],[y,y],lw=1.6,c=ink,solid_capstyle="butt")
        ax.text(x+.5*w,y+off,str(w)+" m",ha="center",va="center",size=7.3)
    save(f,"figS1_geometry")

def figS3():
    f=canvas(157)
    for xx,b,m,c,fc in [(78,6,"o",blue,white),(111,7,"^",teal,teal)]:
        mark(f,xx,3.1,m,c,3.65,fc)
        words(f,xx+2.8,3.1,"Configuration "+str(b),7.5)
    words(f,1,3.1,"Event shifts (days)",8.25,bold=True)
    for j,name in enumerate(("First entry","Erection approach","Changeover")):
        words(f,31.6+j*44.7,9.3,name,7.9,bold=True,ha="center")
    for k,(p,q) in enumerate(((gate,cap),(promo,gate),(beam3,beam1))):
        top=18.9+k*45
        n=sum((p,s) in A and (q,s) in A for s in seeds)
        head(f,.75,top-4.1,"abc"[k],f"{short[p]} − {short[q]}  (n = {n})")
        for j in range(3):
            ax=axes(f,11.75+44.7*j,top,39.6,36.15)
            ax.set(xlim=(-31.7,6.9),xticks=[-30,-20,-10,0,5])
            strip(ax,seeds,not j)
            ax.axvline(0,c=grey,lw=.66)
            if k<2:
                ax.set_xticklabels([])
            for i,s in enumerate(seeds):
                if (p,s) not in A or (q,s) not in A:
                    ax.axhspan(i-.43,i+.43,fc=pale,zorder=2)
                    if j==1:ax.text(-12,i,"No pair",ha="center",va="center",c=grey,size=7.25)
                    continue
                a,b=A[p,s],A[q,s]
                for z,t,m,c,fc in [(6,-.19,"o",blue,white),(7,.19,"^",teal,teal)]:
                    diff=(*np.subtract(early(a,z),early(b,z)),delta(a,b,z))[j]
                    assert -31.7<diff<6.9
                    ax.plot(diff,i+t,m,ms=3.58,mew=.77 if z==6 else .51,mec=c,mfc=fc)
    for j in range(3):
        words(f,31.55+j*44.7,153,"Shift (days)",7.7,ha="center")
    save(f,"figS3_long_blocks")

def figS4():
    f=canvas(80)
    cmap=LinearSegmentedColormap.from_list("signed",["#075851","#5BB6A8","#F5FAF9","#F2B396","#963C1C"],257)
    for j,(p,q) in enumerate(((gate,beam1),(promo,beam3))):
        head(f,.65+j*69.1,3.45,"ab"[j],f"{short[p]} − {short[q]}  (days)")
        ax=axes(f,10.8+67*j,12,63.4,53)
        ax.set(xlim=(-.5,7.5),ylim=(7.5,-.5),xticks=range(8),xticklabels=range(1,9),
               yticks=range(8),yticklabels=[] if j else seeds)
        ax.tick_params(length=0,pad=2.4)
        ax.xaxis.tick_top()
        ax.spines[:].set_visible(False)
        for i,s in enumerate(seeds):
            if (p,s) not in A or (q,s) not in A:
                ax.add_patch(Rectangle((-.5,i-.5),8,1,ec=white,fc=pale))
                ax.text(3.5,i,short[p if (p,s) not in A else q]+" incomplete",ha="center",va="center",color=grey,size=7.6)
                continue
            for z in range(8):
                v=delta(A[p,s],A[q,s],z+1)
                assert -13<v<13
                col=cmap(.5+v/26)
                ax.add_patch(Rectangle((z-.5,i-.5),1,1,ec=white,fc=col,lw=.62))
                txt=(f"{v:+.2f}" if 0<abs(v)<.05 else f"{v:+.1f}" if v else "0").replace("-","−")
                lum=lambda t:t/12.92 if t<=.04045 else ((t+.055)/1.055)**2.4
                bright=sum(lum(k)*w for k,w in zip(col,(.2126,.7152,.0722)))
                ax.text(z,i,txt,size=7.05 if len(txt)>4 else 7.32,ha="center",va="center",
                        color="#000000" if (bright+.05)**2>=.0525 else white)
    cb=axes(f,42,69,60,3.15)
    cb.imshow(np.linspace(0,1,257).reshape(1,-1),aspect="auto",extent=(-13,13,0,1),cmap=cmap)
    cb.set(xticks=[-12,-6,0,6,12],yticks=[])
    cb.spines[:].set_visible(False)
    words(f,35.8,70.5,"Earlier",7.45,ha="right")
    words(f,108.4,70.5,"Later",7.45)
    save(f,"figS4_search")

def figS5():
    f=canvas(77)
    h=[nodes(B[n]) for n in ["M00_RELAX_BOTH","M01_RELAX_RAIL","M10_RELAX_YARD",base,"RELEASE_DELIVERY"]]
    u,v,w,b,e=h
    data=[b-w-v+u,e-b]
    ax=axes(f,14.9,10,120.75,54.3,"x")
    strip(ax,range(1,9),True,False,False)
    ax.set(xlim=(-5.35,5.65),xticks=[-4,-2,0,2,4],xlabel="Difference in changeover time (days)",ylabel="Configuration")
    ax.axvline(0,lw=.72,c=grey)
    for vals,y,c,x,lab,idx in [(data[0],-.18,blue,26.3,"Rail × yard interaction",[4,7,8]),
                                 (data[1],.18,clay,80,"Delivery − pickup",[1,5,8])]:
        style = dict(facecolor=c,edgecolor="none") if y<0 else dict(facecolor=white,edgecolor=c,hatch="////",lw=.57)
        f.add_artist(Rectangle((x/W,1-4.57/f.mm),6/W,1.84/f.mm,transform=f.transFigure,**style))
        words(f,x+8.25,3.65,lab,7.75)
        for i,val in enumerate(vals):
            if abs(val)>1e-10:
                ax.barh(i+y,val,height=.295,**style)
        for i in idx:
            a=vals[i-1]
            if abs(a)<1e-10:a=0
            label=f"{a:+.2f}".replace("-","−") if a else "0"
            ax.text(a+(.1 if a>=0 else -.1),i-1+y,label,va="center",ha="left" if a>=0 else "right",size=7.34,color=ink)
    save(f,"figS5_coupling")

def count(m,t):
    return m["lift_progress_curve"][bisect.bisect_right(m["lift_progress_curve"],[t,float("inf")])-1][1]
def area(ref,m):
    grid=sorted({210.}|{x for z in (ref,m) for x,v in z["lift_progress_curve"] if x>210})
    return sum((b-a)*max(0,count(ref,a)-count(m,a)) for a,b in zip(grid,grid[1:]))

def figS6():
    f=canvas(162)
    shared=[s for s in seeds if (promo,s) in A]
    assert len(shared)==7
    for x,p in [(93.4,base),(116.1,promo)]:
        segment(f,x,3.1,x+6.85,3.1,colour[p],1.02,"-" if p==base else "--")
        mark(f,x+3.4,3.1,marker[p],colour[p],3.52,white if p==base else purple)
        words(f,x+8.6,3.1,short[p],7.55)
    head(f,.9,3.1,"a","Time to reveal (simulated hours)")
    head(f,.9,34.8,"b","Change in completed lifts from nominal")
    head(f,.9,81.3,"c","Cumulative shortfall (thousand lift-days)")
    head(f,.9,126.2,"d","Compound interaction (days)")
    for j,sc in enumerate(("S1","S2","S3")):
        x=14+j*43.7
        w=37.65
        words(f,x+w/2,9.2,sc+"   "+["Outage","Material delay","Compound"][j],7.8,bold=True,ha="center")
        ax=axes(f,x,12.8,w,11.85,"x")
        ax.set(xlim=(-1,30),xticks=range(0,31,6),ylim=(1.49,-.49),yticks=[],yticklabels=[])
        ax.spines["left"].set_visible(False)
        times=[]
        for u,p in enumerate((base,promo)):
            t=[(C[sc,p,s]["disruption_audit"]["revealed_at_us"]/day-210)*24 for s in shared]
            times+=t
            # Vertical stacking only prevents coincident symbols. All time coordinates are exact.
            rows=[[] for _ in range(4)]
            for v in sorted(t):
                for r in rows:
                    if not r or v-r[-1]>1.24:
                        r.append(v)
                        break
                else:raise AssertionError(t)
            rows=[r for r in rows if r]
            for r,items in enumerate(rows):
                for v in items:
                    ax.plot(v,u+(r-(len(rows)-1)/2)*.255,marker[p],ms=2.95,
                            mfc=white if p==base else purple,mec=colour[p],mew=.7 if p==base else .49)
        assert sum(v<=6 for v in times)==[11,8,9][j]
        ax=axes(f,x,39.45,w,29.6,"y")
        if j!=1:
            spans=[C[sc,p,s]["disruption_audit"]["materialized_outages_us"]["Crane_2"][0]
                   for p in (base,promo) for s in shared]
            ax.axvspan(min(z[0] for z in spans)/day-210,max(z[1] for z in spans)/day-210,
                       fc="#E1E9EF",zorder=-1)
        ax.axhline(0,lw=.55,color=edge)
        ax.axvline(0,lw=.65,color=grey)
        if j>0:ax.axvline(5,lw=.8,color=clay,ls=":")
        grid_t=np.arange(205,230.01,.25)
        for p in (base,promo):
            diffs=np.array([[count(C[sc,p,s],t)-count(A[p,s],t) for t in grid_t] for s in shared])
            v=diffs.mean(axis=0)
            assert min(v)>-35 and max(v)<15
            ax.step(grid_t-210,v,where="post",color=colour[p],ls="-" if p==base else (0,(3,1.8)),lw=.9)
        ax.set(xlim=(-5,20),ylim=(-35,15),xticks=range(-5,21,5),yticks=[-30,-20,-10,0,10])
        if j:ax.tick_params(labelleft=False)
        ax=axes(f,x,85.45,w,31.3,"x")
        strip(ax,shared,not j,False)
        ax.set(xlim=(-.8,17.6),xticks=[0,5,10,15])
        gaps=np.array([[area(A[p,s],C[sc,p,s])/1000 for p in (base,promo)] for s in shared])
        assert sum(gaps[:,1]>gaps[:,0])==5 and gaps.max()<17.5
        for i,(v,z) in enumerate(gaps):
            ax.plot([v,z],[i-.19,i+.19],lw=.67,color=edge)
            ax.plot(v,i-.19,"o",ms=3.45,mew=.8,mfc=white,mec=blue)
            ax.plot(z,i+.19,"D",ms=3.12,mew=.48,color=purple)
    words(f,76.1,76.26,"Days from onset",7.7,ha="center")
    ax=axes(f,27.5,130.1,112.3,25.1,"x")
    arms=[pr,beam,base,beam3,promo]
    strip(ax,[short[p] for p in arms],True,False)
    ax.axvline(0,lw=.7,color=grey)
    ax.set(xlim=(-35,35),xticks=range(-30,31,10))
    for i,p in enumerate(arms):
        values=sorted(delta(C["S3",p,s],C["S1",p,s])-delta(C["S2",p,s],A[p,s])
                      for s in seeds if (p,s) in A)
        assert abs(max(values,key=abs))<35
        levels=[[] for _ in range(4)]
        for v in values:
            for row in levels:
                if not row or v-row[-1]>.94:
                    row.append(v)
                    break
            else:raise AssertionError(values)
        levels=[row for row in levels if row]
        for k,row in enumerate(levels):
            for v in row:
                ax.plot(v,i+(k-(len(levels)-1)/2)*.298,marker[p],ms=3.45,mec=colour[p],
                        mfc=white if p==base else colour[p],mew=.83 if p in (base,pr) else .45)
    save(f,"figS6_progress")

if __name__=="__main__":
    fun=[fig04,fig05,fig06,fig07,fig08,fig09,figS1,figS3,figS4,figS5,figS6]
    options={fn.__name__[3:].lstrip("0"):fn for fn in fun}
    for key in sys.argv[1:] or options:
        options[key.removeprefix("fig").lstrip("0")]()
