"""Study design and frozen fixed-input deployment comparisons."""
from pub_style_v5 import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, FancyBboxPatch
from v5_evidence import ANCHOR_NAMES, VOTE_LIMIT, anchors

GROUPS={
    "Prognostic": ("PIANOS","ColoGuideEx","ColoGuidePro","3-GPS","Chen_16GP"),
    "Molecular subtype": ("CMScaller","CRIS_NTP","PDSclassifier","CRIS_kTSP","iCMS_DQ"),
    "Archival": ("Guinney_RF","Guinney_SSP","UCAN_CRPS","ReProMSig_II"),
}
ARCHIVE={"Guinney_RF":"Guinney RF","Guinney_SSP":"Guinney SSP",
         "UCAN_CRPS":"U-CAN CRPS","ReProMSig_II":"ReProMSig"}
YES,NO,NA="#24568A","#FFFFFF","#9AA5B1"
ABSENT_EDGE="#CBD5E1"


def design(f,t):
    panel(f,5,171,"a")
    a=ax(f,6,130,171,36,mute=True)
    a.set(xlim=(0,171),ylim=(0,36))
    den=sub(data("S1"),record_set="patient_denominator")
    u=one(den,cohort="UCAN",stratum="II+III",scope="eligible")
    tc=one(den,cohort="TCGA",stratum="II+III",scope="PFI_complete")
    geo=one(den,cohort="GSE241101")
    family=t.tool_family_id.nunique()
    impl=t.implementation_id.nunique()
    executed=t.executed_status.ne("NOT_EXECUTED").sum()
    nodes=[
        (1,20.1,44,14.1,f"3 CRC cohorts\nU-CAN (n = {int(u.n)}) · TCGA (n = {int(tc.n)})\nGSE241101 (n = {int(geo.n)})"),
        (1,2,44,14.1,f"{family} classifier families\n{impl} implementations\n{executed} executed · {impl-executed} archival"),
        (56,12,25,13,"Unit\ninvariance"),
        (86,12,25,13,"Peer\ncomposition"),
        (116,12,25,13,"Reference\nfreezing"),
        (146,12,25,13,"Recurrence &\nmultiregional"),
    ]
    for x,y,w,h,caption in nodes:
        a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.04,rounding_size=1.15",
                                  fc="white",ec="#495360",lw=.8))
        a.text(x+w/2,y+h/2,caption,ha="center",va="center",size=6.7,linespacing=1.13,weight="bold")
    a.plot([45,50,50,45],[27,27,9,9],color=INK,lw=.8)
    for start,end,y in [(50,56,18.5),(81,86,18.5),(111,116,18.5),(141,146,18.5)]:
        a.annotate("",(end,y),(start,y),arrowprops=dict(arrowstyle="-|>",lw=.8,color=INK,shrinkA=0,shrinkB=.3))


def attributes(r):
    i=r.implementation_id
    executed=int(r.executed_status!="NOT_EXECUTED")
    if executed:
        peer=0 if r.companion_dependence.startswith("empirical no") else 1
        missing=int(i in {"Chen_16GP","CMScaller","CRIS_NTP"})
        concentrated=int(i=="PDSclassifier")
    else:
        peer={"Guinney_RF":1,"UCAN_CRPS":1}.get(i,-1)
        missing=concentrated=-1
    u=i in {"iCMS_DQ","UCAN_CRPS","CMScaller","Guinney_RF","Guinney_SSP"}
    tc=i in {"PIANOS","Chen_16GP","iCMS_DQ","CMScaller","CRIS_NTP","CRIS_kTSP","UCAN_CRPS","Guinney_RF","Guinney_SSP"}
    return (1 if executed else -1,peer,missing,concentrated,int(u),int(tc))


def deployment(f,t):
    panel(f,5,124,"b")
    a=ax(f,5,16,91,104,mute=True)
    a.set(xlim=(0,94),ylim=(0,104))
    xs=[29,41,53,65,77,89]
    titles=("Executed","Peer-\ndependent","Missing /\nzero-var","Output\nfocus","Prior\nU-CAN","Prior\nTCGA")
    for x,txt in zip(xs,titles):
        a.text(x,98,txt,ha="center",va="center",weight="bold",linespacing=1)
    lookup={-1:NA,0:NO,1:YES}

    def tile(x,y,w,h,value):
        a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0,rounding_size=.4",
                    fc=lookup[value],ec=ABSENT_EDGE if value==0 else "none",lw=.65 if value==0 else 0))

    y=90
    for group,ids in GROUPS.items():
        a.text(0,y,group,va="center",weight="bold",size=7.1)
        y-=5.3
        for implementation in ids:
            row=one(t,implementation_id=implementation)
            a.text(1,y,ARCHIVE.get(implementation,row.model),va="center")
            for x,value in zip(xs,attributes(row)):
                tile(x-3.8,y-1.4,7.6,2.8,value)
            y-=4.65
        y-=2.3
    for x,label,value in [(1,"Present",1),(23,"Absent",0),(47,"Unrun / NA",-1)]:
        tile(x,.6,5,2.8,value)
        a.text(x+6,2,label,va="center")


def heat(f,unit):
    panel(f,98,124,"c")
    a=ax(f,98,64.2,80,53,mute=True)
    a.set(xlim=(0,80),ylim=(0,53))
    xs=(27,38,49,60,74)
    for x,name in zip(xs,("Solo","Shift +2","Var ×2","Order","State Δ")):
        a.text(x,50.8,name,ha="center",va="center",weight="bold")
    models=[*PROG,"CMScaller native FDR","CRIS NTP","PDSclassifier",*CONTROLS]
    for i,m in enumerate(models):
        y=46-4.55*i
        q=sub(unit,model=m,input_set="TCGA" if m=="Chen 16-GP" else "UCAN")
        assert len(q)==240
        a.text(0,y,display(m),va="center",size=6.5)
        for x,case in zip(xs,("random","shift_+2","spread_x2","reordered")):
            z=sub(q,scenario=case)
            assert z.anchor.nunique()==20
            both=z.jointly_classified.eq(True).sum()
            rate=z.class_flip.eq(True).sum()/both if both else np.nan
            color=mix("#B84233",.07+min(.69,rate*1.5)) if both else "#EAECEF"
            a.add_patch(Rectangle((x-5.15,y-2),10.3,4,fc=color,ec="none"))
            a.text(x,y,pct(rate,0),ha="center",va="center",color="white" if both and rate>.37 else INK)
        state=int(q.status_changed.eq(True).sum())
        a.add_patch(Rectangle((xs[-1]-5.15,y-2),10.3,4,fc=mix(NAVY,.07+min(.58,state/100)),ec="none"))
        a.text(xs[-1],y,str(state),ha="center",va="center",color="white" if state>=45 else INK)
    a.text(42,1.1,"Hard flips (%)",ha="center")
    a.text(74,1.1,"Called ↔ NA",ha="center")
    cm_hard=LinearSegmentedColormap.from_list("hard-flips",(mix("#B84233",.07),mix("#B84233",.76)))
    cm_state=LinearSegmentedColormap.from_list("state-changes",(mix(NAVY,.07),mix(NAVY,.65)))
    ramp_key(f,133.2,60.7,12,cm_hard,"0","≥46%")
    ramp_key(f,167.2,60.7,6.8,cm_state,"0","≥58")


def votes(f,cases):
    panel(f,98,59.8,"d")
    key=ax(f,121,51.6,56.5,6,mute=True)
    key.set(xlim=(0,56.5),ylim=(0,6))
    swatches(key,3,[(0,"Low risk","#E4EDF7"),(20,"High risk","#FAE6E3")],w=3.2)
    for i,name in enumerate(("PIANOS","ColoGuideEx","3-GPS")):
        y=39.8-i*13
        cut=VOTE_LIMIT[name]
        values=cases[name]
        bottom=min(np.nanmin(values),cut)-max(.45,(np.nanmax(values)-np.nanmin(values))*.14)
        top=max(cut,np.nanmax(values))+max(.6,(np.nanmax(values)-np.nanmin(values))*.28)
        a=ax(f,124,y,53,10.4)
        a.set(xlim=(-.48,5.48),ylim=(bottom,top),xticks=[],yticks=[])
        a.spines["left"].set_visible(False)
        a.axhspan(bottom,cut,fc="#E4EDF7",lw=0)
        a.axhspan(cut,top,fc="#FAE6E3",lw=0)
        a.axhline(cut,ls="--",lw=.65,color=STATUS[0])
        note(f,98,y+6.4,f"{name} ({ANCHOR_NAMES[name]})",weight="bold")
        note(f,98,y+2.9,f"High ≥{cut} votes",color=NEUTRAL)
        for col,value in enumerate(values):
            if np.isnan(value):
                a.text(col,bottom+(top-bottom)*.22,"NA",ha="center",va="center",color=NEUTRAL)
                continue
            shade=STATUS[0] if value>=cut else NAVY
            a.plot([col,col],[bottom,value],lw=.75,color=shade)
            a.plot(col,value,ls="none",marker="o",ms=3.1,color=shade)
            a.annotate(str(int(value)),(col,value),(0,3.4),textcoords="offset points",ha="center",va="bottom",size=6.5)
    for i,label in enumerate(("Solo","+10","+30","+100","Shift +2","Var ×2")):
        note(f,124+53*(i+.48)/5.96,8.8,label,ha="center")
    note(f,149.8,5.7,"Peers added / perturbed",ha="center")


def build():
    f=make("1",175)
    t=data("T1")
    unit,cases=anchors()
    design(f,t)
    deployment(f,t)
    heat(f,unit)
    votes(f,cases)
    return f


if __name__=="__main__":
    export(build())
