"""Published-record competing risks, vote boundaries, and directional changes."""
from pub_style_v5 import *
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from v5_evidence import GROUPS,VOTE_LIMIT,follow_up

GROUP_COL=(ORANGE,NAVY,GREEN)
GROUP_TEXT=("Unstable ≥20%","Stable high","Stable low")
STAGE=("Stage II/III","Stage II","Stage III")
RISK_DAYS=(0,365,730,1095)


def curves(f,results):
    panel(f,5,194,"a")
    key=[Line2D([],[],color=c,label=m,lw=1.15) for c,m in zip(GROUP_COL,GROUP_TEXT)]
    key.append(Line2D([],[],color=NEUTRAL,ls="--",label="Competing death",lw=.75))
    f.legend(handles=key,loc="center",bbox_to_anchor=pos(f,92,191.1)[:2],ncol=4,
             handlelength=1.25,columnspacing=.8)
    maximum=max(curve[4][-1] for _,item,_ in results.values() for curve in item.values())
    ymax=np.ceil(100*maximum/10)*10
    for i,(model,st) in enumerate(zip(PROG,STAGE)):
        x=16+56*i
        rows,parts,pooled=results[model]
        a=ax(f,x,147,47,31)
        a.set(xlim=(-12,1107),ylim=(-.7,ymax+1),xticks=RISK_DAYS,yticks=np.arange(0,ymax+1,10))
        a.grid(axis="y",color=GRID,lw=.4)
        a.set_xlabel("Time since surgery (d)",size=7,labelpad=1.65)
        if i==0:
            a.set_ylabel("Cumulative incidence (%)",size=7)
        a.step(pooled[0],pooled[2]*100,where="post",color=NEUTRAL,ls="--",lw=.85)
        note(f,x+23.5,182.1,f"{model} ({st.removeprefix('Stage ')}, n = {len(rows)})",ha="center",weight="bold")
        for j,(group,col) in enumerate(zip(GROUPS,GROUP_COL)):
            t,rec,death,lo,hi=parts[group]
            a.fill_between(t,100*lo,100*hi,step="post",color=col,alpha=.105,lw=0)
            a.step(t,100*rec,where="post",color=col,lw=1.05)
            at=sub(rows,group=group)
            y=132.1-3.6*j
            f.add_artist(FancyBboxPatch(pos(f,x-4.25,y-.83,1.66,1.66)[:2],
                1.66/f._publication[1],1.66/f._publication[2],
                boxstyle="round,pad=0,rounding_size=.00115",transform=f.transFigure,
                facecolor=col,edgecolor="none"))
            for day in RISK_DAYS:
                note(f,x+47*(day+12)/1119,y,str(int(at.day.ge(day).sum())),ha="center")
    note(f,5,136.3,"At risk",ha="left",weight="bold")


def boundary(f,results):
    panel(f,5,118.1,"b")
    point_key(f,115.5,[(119,"Recurrence",STATUS[0]),(140,"Death",STATUS[1]),(156,"Event-free",STATUS[2])])
    ymax=max(100*rows.fraction.max() for rows,_,_ in results.values())
    ymax=max(30,10*np.ceil(ymax/10))
    for j,m in enumerate(PROG):
        x=16+56*j
        rows=results[m][0]
        threshold=VOTE_LIMIT[m]
        max_votes=(35,13,7)[j]
        a=ax(f,x,79.5,47,26.5)
        ticks=([0,10,18,25,35],[0,3,5,10,13],[0,1,3,5,7])[j]
        a.set(xlim=(-.85,max_votes+.85),ylim=(-3.4,ymax+2.4),xticks=ticks,yticks=np.arange(0,ymax+1,20))
        a.grid(axis="y",color=GRID,lw=.4)
        a.axvline(threshold-.5,color=STATUS[0],ls="--",lw=.65)
        a.axhline(20,color=NEUTRAL,ls=":",lw=.6)
        for event,col in [(0,STATUS[2]),(2,STATUS[1]),(1,STATUS[0])]:
            z=rows.loc[rows.event.eq(event)].sort_values(["score","fraction"],kind="stable")
            jitter=(np.remainder(np.arange(len(z))*.61803398875,1)-.5)*.63
            a.scatter(z.score+jitter,100*z.fraction,s=4.2 if event==0 else 6,c=col,
                      alpha=.9 if event==1 else .6,zorder=5 if event==1 else 2 if event==0 else 3,linewidths=0)
        note(f,x+23.5,110,f"{m} (high ≥{threshold})",ha="center",weight="bold")
        if j==0:
            a.set_ylabel("Hard flips (%)",size=7)
    note(f,92,71.5,"Baseline votes",ha="center",size=7)


def cumulative_summary(f,d):
    panel(f,5,67.6,"c")
    key=ax(f,24,59,96,5,mute=True)
    key.set(xlim=(0,96),ylim=(0,5))
    swatches(key,2.5,[(0,"Recurrence",STATUS[0]),(21,"Death without recurrence",STATUS[1]),
                     (55,"Event-free",STATUS[2])])
    bar=frame(ax(f,33,14,29,41),(0,100),(14,55),[0,50,100],left=False)
    forest=frame(ax(f,85,14,33,41),(-1,46),(14,55),[0,20,40],left=False)
    for xpos,lbl in [(66.5,"Rec"),(73,"Death"),(80,"Free")]:
        note(f,xpos,56.8,lbl,ha="center",weight="bold")
    for i,m in enumerate(PROG):
        note(f,5,54-13.2*i,m,weight="bold")
        for j,(g,col) in enumerate(zip(GROUPS,GROUP_COL)):
            q=one(d,model=m,group=g)
            y=50.3-13.2*i-3.6*j
            note(f,5,y,GROUP_TEXT[j],color=col)
            counts=np.array([q.recorded_recurrences,q.competing_deaths,q.no_recorded_event])
            offset=0
            for k,(n,shade) in enumerate(zip(counts,STATUS)):
                width=100*n/q.n
                bar.barh(y,width,left=offset,height=2.65,color=shade,edgecolor="white",lw=.32)
                note(f,(66.5,73,80)[k],y,str(int(n)),ha="center")
                offset+=width
            marker(forest,100*q.cif_1095,y,100*q.lo95_wilson,100*q.hi95_wilson,col,size=3.4)
    note(f,47.5,5.8,"Patients (%)",ha="center")
    note(f,101,5.8,"3-yr CIF (%)",ha="center")


def butterfly(f,d):
    panel(f,125,67.6,"d")
    a=frame(ax(f,135,19,43,33),(-78,78),(-.5,2.6),[-60,-30,0,30,60],left=False)
    a.set_xticklabels(["60","30","0","30","60"])
    a.axvline(0,color=INK,lw=.6)
    for i,m in enumerate(PROG):
        y=2-i
        q=one(d,model=m,group=GROUPS[0])
        n=np.array([q.high_to_low_repeats,q.low_to_high_repeats])
        v=100*n/n.sum()
        note(f,135,19+33*(y+.5)/3.1+5.05,m,weight="bold")
        for j,sign in enumerate((-1,1)):
            a.barh(y,sign*v[j],height=.39,color=(NAVY,NAVY_LT)[j])
            a.text(sign*v[j]*.52,y,f"{v[j]:.0f}%",ha="center",va="center",color="white" if j==0 else INK)
    note(f,146,10.4,"High → low",ha="center",color=NAVY)
    note(f,169,10.4,"Low → high",ha="center",color=INK)
    note(f,157,5.8,"Share of hard flips (%)",ha="center",size=7)


def build():
    f=make("4",203)
    out=follow_up()
    d=data("4")
    curves(f,out)
    boundary(f,out)
    cumulative_summary(f,d)
    butterfly(f,d)
    return f


if __name__=="__main__":
    export(build())
