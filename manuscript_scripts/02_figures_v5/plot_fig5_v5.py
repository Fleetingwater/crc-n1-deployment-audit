"""Pair-level regional audit, platform-specific summaries, and deployment protocol."""
from pub_style_v5 import *
from matplotlib.colors import ListedColormap, LinearSegmentedColormap, PowerNorm
from matplotlib.patches import Rectangle
from plot_fig2_v5 import cleaned
from spatial_v5 import CMS_LABELS, prognostic_counts, spatial

ORDER=(*PROG,"CMScaller","CMScaller native FDR","CRIS NTP","CRIS NTP native BH FDR <0.2",
       "CRIS NTP exclude NOXO1","PDSclassifier",*CONTROLS)
REGION_COLORS=("#E0EFEA","#B84233","#E3A54C","#A5B0BC")
CASES=("random","purity_low_vs_high","pure_mss_vs_msi_40")


def tileplot(f,g):
    panel(f,6.4,192.7,"a")
    v=spatial()[0].loc[[m for m in ORDER if m!="CRIS NTP exclude NOXO1"]]
    counts=v.isin([1,2]).sum()
    v=v.loc[:,counts.sort_values(ascending=False,kind="stable").index]
    np.testing.assert_array_equal(v.isin([1,2]).sum(axis=1),
        g.set_index("model").loc[v.index,"any_disagreement_patients"])
    n=v.shape[1]
    a=ax(f,40,129,105,43,mute=True)
    yy=np.arange(len(v))
    a.imshow(v.to_numpy(),interpolation="none",cmap=ListedColormap(REGION_COLORS),aspect="auto",
             vmin=-.5,vmax=3.5,extent=(.5,n+.5,len(v)-.5,-.5))
    a.set_xlim(.5,n+.5)
    for x in range(1,n):
        a.axvline(x+.5,color="white",lw=.25)
    for y in yy[:-1]:
        a.axhline(y+.5,color="white",lw=.45)
    for i,m in enumerate(v.index):
        note(f,6.4,129+43*(len(v)-i-.5)/len(v),display(m))
    b=ax(f,40,173.6,105,10.1)
    b.bar(np.arange(1,n+1),counts.loc[v.columns].values,width=.78,color=STEEL_BLUE,lw=0)
    top=int(counts.max())
    b.set(xlim=(.5,n+.5),ylim=(0,top+1),yticks=[0,top],xticks=[])
    b.spines["bottom"].set_visible(False)
    note(f,6.4,179.7,"Models with\nany change",va="center",linespacing=1)
    note(f,92.5,187.5,f"Patient rank (n = {n})",ha="center",weight="bold")
    note(f,153,176,"Any change (%)",weight="bold")
    c=ax(f,151,129,23,43,mute=True)
    c.set(xlim=(0,45),ylim=(len(v)-.5,-.5))
    for i,m in enumerate(v.index):
        val=100*one(g,model=m).any_disagreement
        c.barh(i,val,height=.59,color=STEEL_BLUE)
        c.text(val+1,i,f"{val:.1f}",ha="left",va="center",size=6.5)
    key=ax(f,37,121,138,5,mute=True)
    key.set(xlim=(0,138),ylim=(0,5))
    for x,label,color in zip([0,26,60,98],("Concordant","Hard discordance","One-region NA","Both regions NA"),REGION_COLORS):
        key.add_patch(Rectangle((x,1.2),2.3,2.3,fc=color,ec=BORDER,lw=.4))
        key.text(x+3.5,2.35,label,va="center")


def platforms(f,g,d):
    panel(f,6.4,116,"b")
    note(f,61,107.4,"GSE241101 (microarray, n = 96)",ha="center",weight="bold")
    note(f,141,107.4,"U-CAN (RNA-seq, B = 30)",ha="center",weight="bold")
    note(f,92,98.7,"Both NA",ha="center",weight="bold")
    a,b=[frame(ax(f,x,54,44,42),(-3,52),(-.5,12.5),[0,10,20,30,40,50],left=False) for x in (43,119)]
    scenario_colors=(NAVY,GREEN,ORANGE)
    for plot in (a,b):
        row_bands(plot,range(12,-1,-1),.48)
    for i,m in enumerate(ORDER):
        y=12-i
        y_mm=54+42*(y+.5)/13
        note(f,6.4,y_mm,display(m))
        q=maybe(g,model=m)
        if q is not None:
            vals=100*np.array([q.hard_disagreement,q.any_disagreement])
            marker(a,vals[0],y+.19,100*q.hard_lo95,100*q.hard_hi95,HARD_COL,size=3.1,ci_width=.8)
            marker(a,vals[1],y-.19,100*q.any_lo95,100*q.any_hi95,ANY_COL,size=3.1,ci_width=.8)
            note(f,92,y_mm,str(int(q.all_selected_pairs_both_NA_patients)),ha="center")
        else:
            note(f,92,y_mm,"—",ha="center",color=NEUTRAL)
        r=sub(d,model=m,cohort="UCAN",batch_size=30,scenario=CASES).set_index("scenario").reindex(CASES)
        values=100*r.class_flip.dropna()
        if values.empty:
            b.text(2.4,y,"—",va="center",color=NEUTRAL)
        else:
            for case,offset,shade in zip(CASES,(.22,0,-.22),scenario_colors):
                z=r.loc[case]
                marker(b,100*z.class_flip,y+offset,100*z.class_flip_lo95,100*z.class_flip_hi95,
                       shade,size=1.85,ci_width=.8)
    note(f,65,47.4,"Regional disagreement (%)",ha="center",size=7)
    note(f,141,47.4,"Hard flips (%)",ha="center",size=7)
    point_key(f,101.7,[(50,"Hard",HARD_COL),(65,"Any change",ANY_COL)])
    point_key(f,101.7,[(121,"Random",NAVY),(138,"Purity",GREEN),(153,"MSI",ORANGE)])


JACCARD_MODELS=("PIANOS","ColoGuideEx","ColoGuidePro","CMScaller native FDR",
                 "CRIS NTP native BH FDR <0.2","PDSclassifier","3-GPS","iCMS.SSC")


def cochange(f,jaccard):
    panel(f,6.4,43,"c")
    note(f,53.5,42.4,"Jaccard similarity",ha="center",weight="bold")
    names=JACCARD_MODELS
    matrix=jaccard.loc[list(names),list(names)].to_numpy()
    n=len(names)
    v=np.ma.masked_where(np.triu(np.ones(matrix.shape,bool),1),matrix)
    cm=LinearSegmentedColormap.from_list("cochange",["#F3F1EE","#527FA4","#233E59"])
    cm.set_bad("white")
    x,y,w,h=33,6.9,47.6,29
    a=ax(f,x,y,w,h)
    norm=PowerNorm(.72,0,1)
    a.imshow(v,cmap=cm,interpolation="none",norm=norm,aspect="auto")
    legend=LinearSegmentedColormap.from_list("jaccard-key",cm(norm(np.linspace(0,1,128))))
    ramp_key(f,43.5,37.7,20,legend,"0","1")
    a.set(xticks=range(n),xticklabels=range(1,n+1),yticks=[])
    a.spines["left"].set_visible(False)
    a.tick_params(length=0,pad=1.5)
    for i,name in enumerate(names):
        note(f,6.4,y+h*(n-i-.5)/n,f"{i+1}  {display(name)}",size=6.5)
        for j in range(i+1):
            val=matrix[i,j]
            a.text(j,i,f"{val:.2f}",ha="center",va="center",color="white" if val>.51 else INK,size=6.5)
    for k in range(n-1):
        a.axhline(k+.5,lw=.4,color="white")
        a.axvline(k+.5,lw=.4,color="white")


def observed_grid(f,matrix,x,y,w,h,labels):
    n=len(labels)
    a=ax(f,x,y,w,h)
    cm=LinearSegmentedColormap.from_list("regional_transitions",["#F2F1EB","#709ABB","#244A6C"])
    top=matrix.to_numpy().max()
    a.imshow(matrix.to_numpy(),cmap=cm,vmin=0,vmax=top,interpolation="none",aspect="auto")
    a.set(xticks=range(n),xticklabels=[name.removeprefix("CMS") for name in labels],yticks=range(n),yticklabels=labels)
    a.tick_params(length=0,pad=1.45)
    for s in a.spines.values():
        s.set_visible(False)
    for i in range(n):
        for j in range(n):
            v=matrix.iloc[i,j]
            a.text(j,i,str(v),ha="center",va="center",color="white" if v/top>.61 else INK,size=6.5)
    for k in range(n-1):
        a.axhline(k+.5,lw=.6,color="white")
        a.axvline(k+.5,lw=.6,color="white")
    return cm,top


def transitions(f,cms):
    panel(f,84.4,43,"d")
    note(f,111.5,42.4,f"CMS native FDR (n = {int(cms.to_numpy().sum())} pairs)",ha="center",weight="bold")
    y,h=11.5,24.3
    cmap,top=observed_grid(f,cms,97.4,y,31.0,h,CMS_LABELS)
    ramp_key(f,104.1,37.7,16,cmap,"0",str(top))
    note(f,112.9,5.5,"Region 2 (CMS)",ha="center",size=6.5)
    note(f,86.7,23.5,"Region 1",ha="center",rotation=90)


def prognostic_agreement(f,counts):
    panel(f,135.4,43,"e")
    note(f,157.0,42.4,f"Prognostic (n = {int(counts.n.iloc[0])})",ha="center",weight="bold")
    green,red="#E2EFEA","#B84233"
    legend=ax(f,138.3,36.0,42.4,4.4,mute=True)
    legend.set(xlim=(0,42.4),ylim=(0,4.4))
    swatches(legend,2.2,[(0,"Concordant",green),(17.1,"Hard discordance",red)],w=2.15,h=1.9)
    y,h=11.5,24.3
    a=frame(ax(f,152.2,y,18.8,h),(0,100),(-.5,4.5),[0,50,100],left=False)
    for i,(name,z) in enumerate(counts.iterrows()):
        row=4-i
        yy=y+h*(row+.5)/5
        note(f,135.8,yy,name,ha="left")
        share=100*z.discordance
        a.barh(row,100-share,height=.59,color=green,lw=0)
        a.barh(row,share,left=100-share,height=.59,color=red,lw=0)
        note(f,178.4,yy,pct(z.discordance),ha="right")
    note(f,161.5,5.5,"Patients (%)",ha="center",size=6.5)


def build():
    f=make("5",200)
    g=sub(data("5"),record_set="same_primary_regional_audit")
    _,j,cms,_,_=spatial()
    tileplot(f,g)
    platforms(f,g,cleaned())
    cochange(f,j)
    transitions(f,cms)
    prognostic_agreement(f,prognostic_counts())
    return f


if __name__=="__main__":
    export(build())
