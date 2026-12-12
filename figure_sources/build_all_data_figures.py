"""Rebuild the ten quantitative figures from the anonymised release.

Run with Python 3.10+, Matplotlib and NumPy. Figure S1 uses the printed
dimensions in Table S2 and a rounded outline of the basin in the published map.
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
navy, teal, rust, purple = "#234969", "#00776D", "#AF4B22", "#684889"
ink, grey, pale, rule = "#172F40", "#536877", "#EBF2F5", "#CCD8DD"
pr, beam, base, cap, gate, promo, beam1, beam3 = (
    "PR", "LEGACY_BEAM", "CSCO", "CSCO_CAP50", "CSCO+", "CSCO++", "CSCO_PGB+", "CSCO_PGB++")
policies = [pr, beam, base, cap, beam1, gate, beam3, promo]
short = dict(zip(policies, ["PR", "Legacy beam", "CSCO", "CAP50", "PGB+", "CSCO+", "PGB++", "CSCO++"]))
colour = dict(zip(policies, ["#5C6671", "#9B6D37", navy, rust, "#3F897E", teal, "#8570AC", purple]))
marker = dict(zip(policies, ["x", "^", "o", "s", "v", "o", "^", "D"]))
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

fonts = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({"font.family":"Arial" if "Arial" in fonts else "DejaVu Sans",
    "font.size":8, "axes.labelsize":8, "axes.labelcolor":ink, "axes.edgecolor":grey,
    "axes.linewidth":.55, "axes.spines.top":False, "axes.spines.right":False,
    "xtick.color":ink,"ytick.color":ink, "xtick.labelsize":7.6, "ytick.labelsize":7.6,
    "xtick.major.size":2,"ytick.major.size":2,"xtick.major.width":.55,"ytick.major.width":.55,
    "text.color":ink, "pdf.fonttype":42, "legend.frameon":False, "legend.fontsize":7.6,
    "axes.unicode_minus":True, "mathtext.fontset":"stixsans", "lines.linewidth":1.3})
def canvas(h):
    f=plt.figure(figsize=(W/25.4,h/25.4))
    f.mm=h
    return f
def note(f,x,y,s,bold=False,size=8,c=ink,ha="left"):
    return f.text(x/W,1-y/f.mm,s,fontsize=size,weight="bold" if bold else "normal",color=c,va="center",ha=ha)
def head(f,x,y,letter,s):
    note(f,x,y,letter,True,9,teal)
    note(f,x+5,y,s,True,8.7)
def axes(f,x,y,w,h,grid=None):
    ax=f.add_axes([x/W,1-(y+h)/f.mm,w/W,h/f.mm])
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis=grid,color=rule,lw=.42)
    return ax
def guide(ax,x=0):
    ax.axvline(x,color=grey,lw=.75,zorder=1)
def rows(ax,labels,divider=True):
    ax.set_ylim(len(labels)-.5,-.5)
    ax.set_yticks(range(len(labels)),labels)
    ax.tick_params(axis="y",length=0)
    ax.spines["left"].set_visible(False)
    if divider:
        ax.axhline(4.5,color=grey,ls=":",lw=.7)
def key(f,xx,yy,pp):
    for x,p in zip(xx,pp):
        f.add_artist(Line2D([x/W],[1-yy/f.mm],transform=f.transFigure,ls="",marker=marker[p],ms=4,color=colour[p]))
        note(f,x+2.6,yy,short[p],size=7.8)
def save(f,name):
    f.savefig(OUT/(name+".pdf"), metadata={k:None for k in ("Creator","Producer","CreationDate","ModDate")})
    f.savefig(OUT/(name+".png"),dpi=300,metadata={"Software":None})
    plt.close(f)
    print(name)
def fig04():
    f=canvas(110)
    key(f,[14,44],3,[cap,gate])
    note(f,140,3,"Both relative to ungated CSCO",ha="right",c=grey)
    for k,(x,w,title) in enumerate([(14,54,"Change in WIP (block-days)"),(84,55,"Change in finish (days)")]):
        head(f,x-11,10,"ab"[k],title)
        ax=axes(f,x,15,w,39,"x")
        rows(ax,[str(i) for i in seeds])
        for i,s in enumerate(seeds):
            for p,off in ((cap,-.19),(gate,.19)):
                m,n=A[p,s],A[base,s]
                dx=end(m)-end(n) if k else m["yard"]["occupied_block_days"]-n["yard"]["occupied_block_days"]
                ax.plot(dx,i+off,marker[p],ms=4.1,color=colour[p],mew=.65,mfc="white" if i>=5 else colour[p])
        if k:
            ax.set(xticks=[-15,-10,-5,0,5,10,15],xlim=(-18,16.5))
        else:
            ax.set(xticks=[-2000,-1500,-1000,-500,0],xlim=(-2120,60))
        guide(ax)
    head(f,3,64,"c","The two blocks requiring 60 days of assembly")
    ax=axes(f,31,71,108,27,"x")
    rows(ax,["CSCO","CAP50","CSCO+"]*2,False)
    ax.axhline(2.5,color=rule,lw=.65)
    for j in (6,7):
        note(f,2,77.8+(j-6)*13.5,"B"+str(j),True,c=grey)
        for i,p in enumerate([base,cap,gate]):
            y=(j-6)*3+i
            a,b=np.mean([early(m,j) for m in series(p)],axis=0)
            ax.hlines(y,a,b,color=colour[p],lw=1.5)
            for x,sign in ((a,-1),(b,1)):
                ax.plot(x,y,"o",ms=4,mew=.9,mfc="white" if sign<0 else colour[p],mec=colour[p])
                ax.text(x+sign*4,y,f"{x:.1f}",ha="right" if sign<0 else "left",va="center",size=7.3)
    ax.set(xticks=np.arange(250,401,25),xlim=(238,405),xlabel="Day of first entry (open) and start of erection approach (filled)")
    save(f,"fig04_timing")
def fig05():
    f=canvas(65)
    head(f,2,3,"a","Extra search within each mode")
    head(f,79,3,"b","Fixed ranking, seed 42")
    key(f,[14,44],10,[gate,promo])
    ax=axes(f,13,16,58,37,"x")
    rows(ax,[str(s) for s in seeds])
    guide(ax)
    for i,s in enumerate(seeds):
        for p,q,dy in [(gate,beam1,-.19),(promo,beam3,.19)]:
            y=i+dy
            if (p,s) in A and (q,s) in A:
                v=end(A[p,s])-end(A[q,s])
                ax.hlines(y,0,v,lw=.8,color=colour[p])
                ax.plot(v,y,marker[p],ms=4,color=colour[p])
            else:
                ax.text(-9.4,y,"No pair",size=7,va="center",color=grey)
    ax.set(xticks=[-10,-5,0,5,10],xlim=(-10.5,13.5),xlabel="LNS on minus off (days)")
    ax=axes(f,91,16,48,37,"x")
    rows(ax,["5 d","7 d","10 d","14 d","20 d","Open"],False)
    for i,b in enumerate(["05","07","10","14","20","inf"]):
        v=end(B["CSCO+_L"+b])
        ax.plot(v,i,"o",ms=4.2,mec=teal,mfc="white" if i==5 else teal)
        ax.text(v+.36,i,f"{v:.2f}",va="center",size=7.2)
    ax.set(xticks=[418,420,422,424,426],xlim=(417.7,427.8),xlabel="Programme finish (day)")
    note(f,82,10,"Entry lead",c=grey,size=7.6)
    save(f,"fig05_search")
def fig06():
    f=canvas(60)
    m00,m01,m10,m11,deliv=[nodes(B[k]) for k in ["M00_RELAX_BOTH","M01_RELAX_RAIL","M10_RELAX_YARD",base,"RELEASE_DELIVERY"]]
    for k,(title,vals,c) in enumerate([("Rail × yard interaction (days)",m11-m10-m01+m00,navy),
                                      ("Delivery minus pickup (days)",deliv-m11,rust)]):
        head(f,2+72*k,3,"ab"[k],title)
        ax=axes(f,9+72*k,9,59,39,"y")
        ax.axhline(0,color=ink,lw=.7)
        ax.bar(range(1,9),vals,width=.60,color=c)
        for i,v in enumerate(vals,1):
            ax.text(i,v+(.18 if v>=0 else -.18),f"{v:.2f}".replace("-","−"),ha="center",va="bottom" if v>=0 else "top",size=6.7)
        ax.set(xlim=(.4,8.6),ylim=(-4.7,5.8),yticks=range(-4,6,2),xticks=range(1,9),xlabel="Basin configuration")
    save(f,"fig06_coupling")
def strip(ax,x,y,c):
    # Offset observations vertically so that equal values remain visible.
    for xi,dy in zip(x,np.linspace(-.36,.14,len(x))):
        ax.plot(xi,y+dy,"o",ms=2.9,color=c,mfc="white",mew=.7)
    ax.plot(st.mean(x),y+.33,"D",ms=3.5,mfc=c,mec=ink,mew=.4)
def fig07():
    f=canvas(76)
    clock={(r["scenario"],r["policy"],r["seed"]):r["total_ms"] for r in read("reveal_clock")}
    arms=[pr,beam,base,beam3,promo]
    for k,(x,w,title) in enumerate([(11,30,"Policy gap"),(57,31,"Shock effect"),(111,29,"First feasible")]):
        head(f,[2,49,101][k],3,"abc"[k],title)
        ax=axes(f,x,15,w,49,"x")
        ax.set_ylim(2.52,-.52)
        for j in (.5,1.5):
            ax.axhline(j,color=rule,lw=.7)
        if k<2:
            guide(ax)
            if k==0:
                ax.set_yticks(range(3),["S1","S2","S3"])
            else:
                ax.set_yticks([i+j for i in range(3) for j in [-.21,.21]],["CSCO","CSCO++"]*3,fontsize=7)
            ax.set(xlim=(-22,2) if not k else (-9,10),xticks=[-20,-10,0] if not k else [-8,-4,0,4,8])
        else:
            ax.set_xscale("log")
            ax.set(xticks=[10,100,1000,10000],xticklabels=["10","100","1k","10k"],xlim=(9,16000))
            ax.set_yticks([i+j for i in range(3) for j in np.linspace(-.36,.36,5)],[short[p] for p in arms]*3,fontsize=6.9)
        ax.tick_params(axis="y",length=0)
        ax.spines["left"].set_visible(False)
        for i,sc in enumerate(["S1","S2","S3"]):
            if k==0:
                strip(ax,[end(C[sc,promo,s])-end(C[sc,base,s]) for s in seeds],i,purple)
            elif k==1:
                for p,dy in ((base,-.21),(promo,.21)):
                    vals=[end(C[sc,p,s])-end(A[p,s]) for s in seeds if (p,s) in A]
                    for v,j in zip(sorted(vals)[::2]+sorted(vals)[1::2],np.linspace(-.155,.06,len(vals))):
                        ax.plot(v,i+dy+j,"o",ms=2.5,mec=colour[p],mfc="white",mew=.7)
                    ax.plot(st.mean(vals),i+dy+.155,"D",ms=4,color=colour[p])
            else:
                for p,j in zip(arms,np.linspace(-.36,.36,5)):
                    qs=st.quantiles([clock[sc,p,s] for s in seeds])
                    ax.hlines(i+j,qs[0],qs[-1],color=colour[p],lw=1)
                    ax.plot(qs[1],i+j,marker[p],ms=3.3,color=colour[p])
        ax.set_xlabel(["CSCO++ − CSCO (d)","Shock − nominal (d)","Solver time (ms, log)"][k])
    note(f,3,9.5,"Diamonds mark means",size=7.6,c=grey)
    note(f,50,9.5,"Circles mark seed pairs",size=7.6,c=grey)
    note(f,114,9.5,"Median and IQR",size=7.6,c=grey)
    save(f,"fig07_recovery")


def fig08():
    f=canvas(96)
    head(f,2,3,"a","Gap above the physical lower bound (seconds)")
    ax=axes(f,36,8,105,26)
    ax.set(xlim=(-.5,11.5),ylim=(2.5,-.5))
    for j,k in enumerate(["exact_results","restricted_endpoints"]):
        for i,row in enumerate(exact(k)["cases"]):
            src=exact("exact_results")["cases"][i]
            assert row["pool"]==src["pool"]
            times=[r["J0_us"] if j else r["cost_us"][0] for r in row["runs"] if r["audit_passed"]]
            v=(min(times)-src["physical_lb0_us"])/1e6 if times else None
            ax.add_patch(Rectangle((i-.5,j-.5),1,1,facecolor=pale if v is None else ("#F9E5D8" if v else "#CAEBE4"),ec="white"))
            txt="×" if v is None else ("0" if v==0 else f"{v:.3f}" if v%1 else f"{v:.0f}")
            ax.text(i,j,txt,va="center",ha="center",size=7.2 if v else 8,color=ink)
    ax.spines[["left","bottom"]].set_visible(False)
    for change in exact("restricted_endpoints")["timing_refinements"]:
        i=change["pool"]-1
        gap=change["J0_us"]-exact("exact_results")["cases"][i]["physical_lb0_us"]
        assert gap==0 and change["audit_passed"]
        ax.add_patch(Rectangle((i-.5,1.5),1,1,facecolor="#CAEBE4",ec="white"))
        ax.text(i,2,"0",va="center",ha="center",size=8,color=ink)
    ax.set_yticks([0,1,2],["Full motion","Restricted","Retimed"])
    ax.set_xticks(range(12),["P"+str(i) for i in range(1,13)])
    ax.tick_params(length=0)
    note(f,2,43,"×  No accepted candidate",size=7.5,c=grey)
    note(f,56,43,"●  Passed       ×  Rejected       Outer ring   ≥ 99% of budget",size=7.5,c=grey)
    nf=exact("scaling_pool_new_footprints")["new_footprints_by_pool"]
    allrows=exact("scaling_results")["cases"]
    for g in (0,1):
        head(f,2+72*g,50,"bc"[g],["Fixed sites (s)","New sites required (s)"][g])
        ax=axes(f,12+72*g,56,56,28,"y")
        ax.set_yscale("log")
        ax.set(xticks=[1,2,3,4,5,6],xticklabels=[4,5,6,8,10,12],xlim=(.18,6.75),ylim=(.09,260),
               yticks=[.1,1,10,100],yticklabels=["0.1","1","10","100"],xlabel="Lifts in pool")
        for n in sorted({c["N"] for c in allrows}):
            group=[c for i,c in enumerate(allrows,1) if int(nf[f"pool_{i:02d}"]>0)==g and c["N"]==n]
            for j,c in enumerate(group):
                r,=c["runs"]
                x={4:1,5:2,6:3,8:4,10:5,12:6}[n]+(j-(len(group)-1)/2)*.200
                t=r["solve_time_s"]
                ok=r["audit_passed"]
                ax.plot(x,t,"o" if ok else "x",ms=2.65,mew=.65,color=teal if ok else rust)
                if t>=.99*r["time_limit_s"]:
                    ax.plot(x,t,"o",ms=4.15,mew=.5,mfc="none",mec=grey)
    save(f,"fig08_pools")
def fig09():
    f=canvas(96)
    head(f,2,3,"a","Completions in three starts per layout")
    rec=[r for r in read("panel_d_transfer_summary")["topo_records"] if r["group"]=="multi_topo_14x3"]
    order=sorted({r["topology"] for r in rec})
    arms=["LEGACY_FULL","CSCO","CSCO-Cascade","CSCO+-Cascade","CSCO+-Cascade-Adapt50"]
    ax=axes(f,30,9,111,28)
    ax.set(xlim=(-.5,13.5),ylim=(4.5,-.5))
    for i,name in enumerate(order):
        for j,arm in enumerate(arms):
            group=[r for r in rec if r["topology"]==name and r["arm"]==arm]
            assert len(group)==3
            v=sum(int(r["certified"]) for r in group)
            ax.add_patch(Rectangle((i-.5,j-.5),1,1,fc=["#F4CEB6","#F5E7DA","#D5E6E9",teal][v],ec="white"))
            ax.text(i,j,v,ha="center",va="center",size=7.5,color="white" if v==3 else ink)
    ax.spines[["left","bottom"]].set_visible(False)
    ax.set_yticks(range(5),["Legacy full","No cascade","Cascade","Always on","Adapt50"])
    ax.set_xticks(range(14),["C"+str(i) for i in range(1,15)])
    ax.tick_params(length=0)
    head(f,2,48,"b","Always on minus ungated cascade")
    ax=axes(f,17,55,85,29)
    ax.axhline(0,color=grey,lw=.65)
    guide(ax)
    lookup={(r["topology"],r["seed"],r["arm"]):r for r in rec if r["certified"]}
    xy=[]
    for (n,s,p),m in lookup.items():
        if p==arms[3] and (n,s,arms[2]) in lookup:
            r=lookup[n,s,arms[2]]
            xy.append([m[k]-r[k] for k in ["occupied_block_days","completion_days"]])
    x,y=np.array(xy).T
    assert len(x)==36
    ax.scatter(x,y,s=17,facecolors="none",edgecolors=navy,linewidths=.9)
    # Concentric rings retain the original centres when two starts coincide in print.
    paired=[i for i in range(len(x)) if any(np.hypot((x[i]-x[j])*85/31,(y[i]-y[j])*29/2)<.05 for j in range(i))]
    assert len(paired)==4
    ax.scatter(x[paired],y[paired],s=67,facecolors="none",edgecolors=navy,linewidths=.75)
    ax.set(xticks=range(-20,11,5),xlim=(-21,10),ylim=(-1,1),yticks=[-1,-.5,0,.5,1],xlabel="Change in target WIP (block-days)",ylabel="Finish (days)")
    for b,t in [(True,61),(False,78)]:
        a=(y>0) if b else (y<0)
        note(f,108,t,"Earlier" if not b else "Later",True,c=teal if not b else rust)
        note(f,108,t+5,f"{sum(a & (x<0))} with less WIP",size=7.7)
        note(f,108,t+9,f"{sum(a & (x>0))} with more",size=7.7)
    save(f,"fig09_transfer")
def figS1():
    f=canvas(83)
    head(f,2,3,"a","Usable rectangles and gantry reach (metres)")
    boxes=[(0,1.482,2,46.640),(1.482,10.582,2,18.984),(10.582,536.976,2,46.64),
           (646.976,861.220,2,46.64),(1.482,10.582,41.729,46.64),(527.823,830.010,64.571,170.571)]
    def draw(ax):
        ax.set_aspect("equal")
        for i,(u,v,a,b) in enumerate(boxes):
            ax.add_patch(Rectangle((u,a),v-u,b-a,fc="#C0E4DE" if i<5 else "#CCDEEF",ec=teal if i<5 else navy,lw=.65,clip_on=True))
    ax=axes(f,12,9,128,25)
    ax.set(xlim=(-6,927),ylim=(-5,178),xticks=[0,150,300,450,600,750,921],yticks=[0,80,171])
    ax.spines[:].set_visible(False)
    draw(ax)
    ax.add_patch(Rectangle((4,64.571),504,106,fc="#E4EBF0",ec=grey,lw=.55))
    ax.add_patch(Rectangle((0,0),921,171,fill=False,ec=ink,lw=.7))
    ax.add_patch(Rectangle((508,64),413,107,fill=False,ec=rust,lw=1.1,ls="--"))
    for x,y,t in [(255,118,"Building basin"),(270,24,"Yard 1    R3"),(754,24,"R4"),(679,119,"Yard 2    R6")]:
        ax.text(x,y,t,ha="center",va="center",size=7.3)
    for i,x in enumerate((0,500,921)):
        ax.plot(x,76,["o","s","D"][i],ms=4,color=ink,clip_on=False)
    note(f,76,41,"Longitudinal position (m)",size=7.5,ha="center")
    head(f,2,48,"b","Western end of Yard 1")
    ax=axes(f,10,54,42,26)
    ax.set(xlim=(-6,69),ylim=(-1,48))
    draw(ax)
    ax.set_axis_off()
    for x,y,label in [(5.9,10,"R2"),(30,22,"R3")]:
        ax.text(x,y,label,size=7.2,ha="center",va="center")
    ax.annotate("R1",xy=(.74,29),xytext=(-15,29),va="center",size=7.3,arrowprops=dict(arrowstyle="-",lw=.65))
    ax.annotate("R5",xy=(6,44),xytext=(25,44),va="center",size=7.3,arrowprops=dict(arrowstyle="-",lw=.65))
    ax.plot([42,62],[8,8],lw=1.3,color=ink)
    ax.text(52,12,"20 m",size=7.4,ha="center")
    note(f,62,50,"Reach and starting positions",True)
    for i,(t,c,l) in enumerate([("Cranes 1 and 2",ink,"-"),("Crane 3, entries only",rust,"--")]):
        y=57+6*i
        f.add_artist(Line2D([62/W,73/W],[1-y/f.mm]*2,transform=f.transFigure,color=c,lw=1,ls=l))
        note(f,76,y,t)
    for i,x in enumerate([64,90,116]):
        f.add_artist(Line2D([x/W],[1-72/f.mm],transform=f.transFigure,color=ink,marker=["o","s","D"][i],ms=4))
        note(f,x+3,72,"Crane "+str(i+1),size=7.5)
    note(f,62,79,"Symbols locate the initial hook positions.",c=grey,size=7.6)
    save(f,"figS1_geometry")
def figS2():
    f=canvas(103)
    head(f,2,3,"a","Two families of lower bounds (days)")
    ax=axes(f,46,9,94,36,"x")
    rows(ax,["L0   Single count","L1   Tandem time","L2   Common site","L3   Basin order","L4   Closures","L5   Loaded travel","L6   Shared cranes"],False)
    ax.axhline(2.5,color=grey,ls=":",lw=.7)
    for i in range(7):
        v=LB["levels"]["L"+str(i)]["microseconds"]/day
        c=navy if i<3 else teal
        ax.plot(v,i,"s" if i<3 else "o",ms=4.4,color=c)
        ax.text(v+8,i,f"{v:.3f}",color=c,va="center",size=7.5)
    ax.set(xticks=[180,230,280,330,380],xlim=(165,437))
    head(f,2,55,"b","Days above L6 across completed runs")
    ax=axes(f,39,61,101,34,"x")
    rows(ax,[short[p]+"  ("+str(len(series(p)))+")" for p in policies],False)
    for i,p in enumerate(policies):
        d=[end(m)-floors[-1] for m in series(p)]
        ax.hlines(i,min(d),max(d),color=colour[p],lw=1.1)
        ax.plot(st.mean(d),i,marker[p],ms=4,color=colour[p])
    ax.set(xticks=range(0,121,20),xlim=(0,122))
    save(f,"figS2_bounds")


def figS3():
    f=canvas(100)
    head(f,2,3,"a","Days above each stage bound")
    pp=[base,cap,gate,promo]
    key(f,[20,48,78,109],10,pp)
    ax=axes(f,16,15,122,27,"y")
    for p,ls in zip(pp,["-","--","-.",":"]):
        vals=np.mean([nodes(m) for m in series(p)],axis=0)-floors
        ax.plot(range(1,9),vals,marker=marker[p],ls=ls,color=colour[p],ms=3.6,lw=1.15)
    ax.set(xlim=(.8,8.2),xticks=range(1,9),yticks=range(0,61,15),ylabel="Days")
    head(f,2,52,"b","Mode 3 search effect by seed and configuration (days)")
    ax=axes(f,16,58,122,36)
    ax.set(xlim=(-.5,7.5),ylim=(7.5,-.5))
    cm=LinearSegmentedColormap.from_list("changes",[teal,"#F3F6F8",rust])
    for i,s in enumerate(seeds):
        if (promo,s) not in A or (beam3,s) not in A:
            ax.text(3.5,i,("CSCO++" if s==303 else "PGB++")+" did not complete configuration 8",size=7.2,ha="center",va="center",color=grey)
            continue
        for j,v in enumerate(nodes(A[promo,s])-nodes(A[beam3,s])):
            ax.add_patch(Rectangle((j-.5,i-.5),1,1,ec="white",fc=cm(.5+v/18)))
            ax.text(j,i,f"{v:+.1f}".replace("-","−"),va="center",ha="center",size=7.4,color="white" if abs(v)>7.1 else ink)
    ax.set_xticks(range(8),range(1,9))
    ax.set_yticks(range(8),seeds)
    ax.set_ylabel("Seed")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    save(f,"figS3_stages")
def figS4():
    f=canvas(103)
    pp=[pr,beam,base,promo]
    for p,x,ls in zip(pp,[4,32,77,110],["--",":","-","-."]):
        f.add_artist(Line2D([x/W,(x+8)/W],[1-3.5/f.mm]*2,transform=f.transFigure,color=colour[p],lw=1.3,ls=ls))
        note(f,x+10,3.5,short[p],size=7.7)
    times=np.arange(205,230.001,.25)
    def at(m):
        x,y=zip(*m["lift_progress_curve"])
        return np.array([y[bisect.bisect_right(x,t)-1] for t in times])
    for i,sc in enumerate(["S1","S2","S3"]):
        x=12+i*44
        head(f,x-3,11,"abc"[i],["Crane outage","Arrival delay","Compound"][i])
        ax=axes(f,x,17,39,26,"y")
        ax.axhline(0,color=rule,lw=.7)
        if i!=1:
            w=np.array([C[sc,p,s]["disruption_audit"]["materialized_outages_us"]["Crane_2"][0] for p in pp for s in seeds])/day-210
            ax.axvspan(w[:,0].min(),w[:,1].max(),fc="#E3EAED",zorder=-1)
        if i>0:
            ax.axvline(5,ls=":",color=rust,lw=.8)
        guide(ax)
        for p,ls in zip(pp,["--",":","-","-."]):
            y=np.mean([at(C[sc,p,s])-at(A[p,s]) for s in seeds if (p,s) in A],axis=0)
            assert min(y)>-46 and max(y)<17
            ax.step(times-210,y,where="post",ls=ls,color=colour[p],lw=.89)
        ax.set(xlim=(-5,20),ylim=(-46,17),xticks=[-5,0,5,10,15,20],yticks=[-40,-20,0])
        if i:
            ax.tick_params(labelleft=False)
    note(f,1.8,15,"Lifts",size=7)
    note(f,76,51,"Days from shock onset",ha="center")
    head(f,2,58,"d","Compound interaction (days)")
    arms=[pr,beam,base,beam3,promo]
    ax=axes(f,30,64,110,32,"x")
    guide(ax)
    rows(ax,[short[p] for p in arms],False)
    for i,p in enumerate(arms):
        vals=[end(C["S3",p,s])-end(C["S1",p,s])-end(C["S2",p,s])+end(A[p,s]) for s in seeds if (p,s) in A]
        strip(ax,vals,i,colour[p])
    ax.set(xticks=range(-30,36,10),xlim=(-32,36))
    save(f,"figS4_compound")

if __name__ == "__main__":
    for fn in (fig04,fig05,fig06,fig07,fig08,fig09,figS1,figS2,figS3,figS4):
        if len(sys.argv)==1 or fn.__name__ in sys.argv[1:]:
            fn()
