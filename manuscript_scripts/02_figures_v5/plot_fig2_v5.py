"""Batch size, horizontal case-mix contrasts, and categorical patient stability."""
from pub_style_v5 import *
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from v5_evidence import CASES,PATIENT_MODELS,design,patient_rates,same

CORE=(*PROG,"CMScaller native FDR","PDSclassifier","CRIS NTP exclude NOXO1")
CONTRASTS=("purity_low_vs_high","pure_mss_vs_msi_40","stage_II80_vs_III80")
SHORT={"CMScaller native FDR":"CMS (FDR)","CRIS NTP exclude NOXO1":"CRIS (−NOXO1)"}
STABILITY=("#E9EDF2","#9ECAE1","#3182BD","#08306B")
OUTSIDE="#D9DEE4"
STAGES=("#93A4AF","#B68676")


def cleaned():
    d=data("2")
    return d[~d.record_set.eq("cris_ntp_sensitivity")|d.output_mode.eq("author_BH_FDR_lt_0.2")]


def dose(f,d):
    panel(f,5,196,"a")
    models=(*PROG,"CMScaller native FDR")
    styles=("-","--",":","-")
    handles=[]
    for i,cohort in enumerate(("UCAN","TCGA")):
        a=ax(f,16+88*i,155,69,27)
        a.set(xlim=(5,105),ylim=(-.7,17),xticks=[10,30,100],yticks=[0,5,10,15])
        a.grid(axis="y",color=GRID,lw=.4)
        a.set_axisbelow(True)
        if i==0:
            a.set_ylabel("Hard flips (%)",size=7)
        for m,style in zip(models,styles):
            z=sub(d,cohort=cohort,model=m,scenario="random").sort_values("batch_size")
            np.testing.assert_array_equal(z.batch_size,[10,30,100])
            c=model_color(m)
            a.fill_between(z.batch_size,100*z.class_flip_lo95,100*z.class_flip_hi95,color=c,alpha=.115,lw=0)
            a.plot(z.batch_size,100*z.class_flip,color=c,ls=style,marker="o",ms=2.7,lw=1)
            if i==0:
                handles.append(Line2D([],[],color=c,ls=style,lw=1,label=m if m in PROG else "CMS (FDR <0.05)"))
        assert sub(d,cohort=cohort,model=CONTROLS,scenario="random").class_flip.dropna().eq(0).all()
        a.plot([10,30,100],[0,0,0],lw=.85,color=GREEN)
        n=one(d,cohort=cohort,model="PIANOS",batch_size=30,scenario="random").scheduled_patients
        note(f,50.5+88*i,186.3,f"{'U-CAN' if i==0 else 'TCGA'} (n = {int(n)})",ha="center",weight="bold")
    handles.append(Line2D([],[],color=GREEN,lw=.85,label="N = 1 controls"))
    f.legend(handles=handles,ncol=5,loc="center",bbox_to_anchor=pos(f,93,194)[:2],columnspacing=1,handlelength=1.55)
    note(f,94,147.7,"Batch size",ha="center",size=7)


def case_mix(f,d):
    panel(f,5,143,"b")
    allocation=[("UCAN",j) for j in range(3)]+[("TCGA",j) for j in (1,2)]
    for k,(cohort,j) in enumerate(allocation):
        x=30+29.5*k+(1 if k>=3 else 0)
        a=frame(ax(f,x,99.6,24,31),(-3,52),(-.55,5.55),[0,25,50],left=False)
        row_bands(a,range(5,-1,-1),.47)
        note(f,x+12,133.3,("Purity","MSI","Stage")[j],ha="center",weight="bold")
        for i,m in enumerate(CORE):
            y=5-i
            if not k:
                note(f,5,99.6+31*(y+.55)/6.1,SHORT.get(m,m))
            z=maybe(d,cohort=cohort,model=m,scenario=CONTRASTS[j],batch_size=30)
            if z is None:
                a.text(3,y,"—",va="center",color=NEUTRAL)
                continue
            hard,any_=100*z.class_flip,100*z.any_disagreement
            marker(a,hard,y+.17,100*z.class_flip_lo95,100*z.class_flip_hi95,HARD_COL,size=4.45,ci_width=.8)
            marker(a,any_,y-.17,100*z.any_disagreement_lo95,100*z.any_disagreement_hi95,ANY_COL,size=4.45,ci_width=.8)
    rules=ax(f,30,136.5,143,5,mute=True)
    rules.set(xlim=(0,143),ylim=(0,5))
    for left,right,co in [(0,83,"U-CAN"),(89.5,143,"TCGA")]:
        rules.plot([left,right],[.4,.4],color=BORDER,lw=.65)
        rules.text((left+right)/2,3,co,ha="center",va="center",weight="bold")
    note(f,72,91.9,"Changed predictions (%)",ha="center",size=7)
    point_key(f,91.9,[(117,"Hard flip",HARD_COL),(139,"Any change",ANY_COL)])


def band(frac):
    return np.select([frac.isna(),frac.eq(0),frac.lt(.20),frac.lt(.5)],[4,0,1,2],default=3)


def burden(f,p,d):
    panel(f,5,86.7,"c")
    for j,(scenario,xx,name) in enumerate(zip(CASES,(29,52,75),("Random","Purity","MSI"))):
        a=frame(ax(f,xx,27.3,17.3,43),(0,100),(-.5,5.5),[0,50,100],left=False)
        note(f,xx+8.65,75.5,name,ha="center",weight="bold")
        for i,m in enumerate(PATIENT_MODELS):
            y=5-i
            if j==0:
                note(f,5,27.3+43*(y+.5)/6,SHORT.get(m,m))
            rows=p[m,scenario].fraction
            buckets=np.bincount(band(rows),minlength=5)
            assert buckets.sum()==rows.size and buckets[4]==rows.isna().sum()
            assert buckets[:4].sum()==rows.notna().sum()
            share=buckets[:4]/buckets[:4].sum()
            q=one(d,model=m,cohort="UCAN",batch_size=30,scenario=scenario)
            same(share[2]+share[3],q.unstable_ge20)
            left=0
            for amount,color in zip(share,STABILITY):
                width=amount*100
                a.barh(y,width,left=left,height=.48,color=color,ec="white",lw=.25)
                left+=width
    note(f,60.5,19.4,"Patients (%)",ha="center",size=7)
    key=ax(f,5,9,93,5,mute=True)
    key.set(xlim=(0,93),ylim=(0,5))
    swatches(key,2.4,[(0,"0%",STABILITY[0]),(15,">0–<20%",STABILITY[1]),
                      (40,"20–<50%",STABILITY[2]),(62,"≥50%",STABILITY[3])],w=3)


def sorted_heat(f,p):
    panel(f,98,86.7,"d")
    names=(PROG[0],"CMScaller native FDR","CRIS NTP exclude NOXO1",PROG[1],PROG[2])
    rates=pd.DataFrame({m:p[m,"random"].fraction for m in names}).reindex(design().index)
    assert rates.shape==(639,5)
    order=rates.PIANOS.sort_values(ascending=False,kind="stable").index
    rates=rates.loc[order]
    matrix=np.vstack([band(rates[m]) for m in names])
    assert np.array_equal(matrix[3]==4,design().loc[order,"stage"].ne("II"))
    assert np.array_equal(matrix[4]==4,design().loc[order,"stage"].ne("III"))
    a=ax(f,124,27.3,52.6,41)
    a.imshow(matrix,interpolation="none",aspect="auto",cmap=ListedColormap([*STABILITY,OUTSIDE]),
             origin="upper",vmin=-.5,vmax=4.5,extent=(.5,639.5,4.5,-.5))
    a.set(xlim=(.5,639.5),xticks=[1,200,400,639],yticks=[])
    a.spines["left"].set_visible(False)
    for y in range(4):
        a.axhline(y+.5,lw=.4,color="white")
    s=ax(f,124,70.5,52.6,3.4,mute=True)
    stage=design().loc[order,"stage"].map({"II":0,"III":1}).to_numpy()
    s.imshow(stage[None,:],interpolation="none",aspect="auto",cmap=ListedColormap(STAGES),vmin=-.5,vmax=1.5)
    for i,m in enumerate(names):
        note(f,98.2,64.2-8.2*i,SHORT.get(m,m))
    note(f,151,20.5,"U-CAN patient rank",ha="center",size=7)
    key=ax(f,99,9,78,5,mute=True)
    key.set(xlim=(0,78),ylim=(0,5))
    swatches(key,2.4,[(0,"Stage II",STAGES[0]),(21,"Stage III",STAGES[1]),(44,"Outside stage scope",OUTSIDE)],w=3)


def build():
    f=make("2",200)
    d=cleaned()
    p=patient_rates()
    dose(f,d)
    case_mix(f,d)
    burden(f,p,d)
    sorted_heat(f,p)
    return f


if __name__=="__main__":
    export(build())
