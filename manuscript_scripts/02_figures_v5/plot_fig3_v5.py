import os
"""Observed reclassification flows, agreement, prevalence and paired ΔAUC2."""
from pub_style_v5 import *
from matplotlib.path import Path as DrawPath
from matplotlib.patches import PathPatch, Rectangle
from v5_evidence import flows

MODELS=(*PROG,"CMScaller nearest","CMScaller native FDR")
REF_TCGA=os.environ.get("CRC_AUDIT_REF_TCGA","TCGA")
REF_UCAN_CV=os.environ.get("CRC_AUDIT_REF_CV","UCAN_5fold")
REFERENCES=(REF_TCGA,REF_UCAN_CV)
SHORT=dict(zip(MODELS,("PIANOS","ColoEx","ColoPro","CMS near.","CMS FDR","PDS")))
CLIN="B_apparent_clinical_baseline_plus_labels"
RAW="A_raw_unadjusted_continuous_votes"
BINARY="A_raw_unadjusted_binary_high_as_1"
FIVE_FOLD="#9BB9D6"
RAW_SCORE="#8DA9C4"


def ribbon(x1,x2,lo1,hi1,lo2,hi2):
    middle=(x2-x1)*.47
    vertices=[(x1,lo1),(x1+middle,lo1),(x2-middle,lo2),(x2,lo2),
              (x2,hi2),(x2-middle,hi2),(x1+middle,hi1),(x1,hi1),(x1,lo1)]
    codes=[DrawPath.MOVETO,*[DrawPath.CURVE4]*3,DrawPath.LINETO,*[DrawPath.CURVE4]*3,DrawPath.CLOSEPOLY]
    return DrawPath(vertices,codes)


def alluvial(a,counts,names,palette):
    a.set(xlim=(0,100),ylim=(0,100))
    size=counts.shape[0]
    gap=3
    scale=(88-(size-1)*gap)/counts.to_numpy().sum()
    starts=[]
    for margin in (counts.sum(axis=1),counts.sum(axis=0)):
        cursor=94
        row=[]
        for value in margin:
            h=int(value)*scale
            row.append(cursor-h)
            cursor-=h+gap
        starts.append(row)
    left,right=starts
    y_left=left.copy()
    y_right=right.copy()
    for i in range(size):
        for j in range(size):
            h=counts.iloc[i,j]*scale
            if h:
                flow=PathPatch(ribbon(13,87,y_left[i],y_left[i]+h,y_right[j],y_right[j]+h),fc=palette[i],
                               alpha=.55 if i!=j else .27,ec="none")
                a.add_patch(flow)
                y_left[i]+=h
                y_right[j]+=h
    for x,lo,hi,side in [(9,left,y_left,"left"),(87,right,y_right,"right")]:
        for i,(y,z) in enumerate(zip(lo,hi)):
            a.add_patch(Rectangle((x,y),4,z-y,fc=palette[i],ec="none"))
            a.text(x-2 if side=="left" else x+6,(y+z)/2,names[i],ha="right" if side=="left" else "left",
                   va="center",size=6.5,color=INK)


def pairs(f):
    panel(f,5,201,"a")
    detail=flows()
    cms,native=detail["CMScaller native FDR"]
    note(f,8,192.8,f"CMScaller (native FDR, n = {int(native.eligible_n)})",weight="bold",size=7.2)
    note(f,16,186.4,"Original",ha="center")
    note(f,88,186.4,"TCGA",ha="center")
    a=ax(f,13,141.5,77,42,mute=True)
    alluvial(a,cms,["CMS1","CMS2","CMS3","CMS4","NA"],CMS_COLORS)
    for x,name in [(102,"PIANOS"),(143,"ColoGuideEx")]:
        matrix,t=detail[name]
        note(f,x+15.2,192.8,f"{name} (n = {int(t.eligible_n)})",ha="center",weight="bold")
        note(f,x+1.3,186.4,"Original",ha="center")
        note(f,x+27.7,186.4,"TCGA",ha="center")
        w=ax(f,x,141.5,30.4,42,mute=True)
        alluvial(w,matrix,("Low","High"),(NAVY_LT,NAVY))


def agreement(f,t):
    panel(f,5,137,"b")
    a=frame(ax(f,29,90,56,37),(0,1.14),(-.6,4.6),[0,.25,.5,.75,1],left=False)
    a.set_xticklabels(["0.0","0.25","0.5","0.75","1.0"])
    for i,m in enumerate(MODELS):
        y=4-i
        note(f,5,90+37*(y+.6)/5.2,SHORT[m])
        for j,ref in enumerate((REF_UCAN_CV,REF_TCGA)):
            val=one(t,model=m,reference=ref).cohens_kappa
            col=(FIVE_FOLD,NAVY)[j]
            yp=y+.19-.38*j
            if pd.notna(val):
                assert 0<=val<=1
                a.barh(yp,val,height=.29,color=col,lw=0)
                a.text(val+.025,yp,fmt(val),va="center",size=6.5)
        if all(pd.isna(one(t,model=m,reference=ref).cohens_kappa) for ref in REFERENCES):
            a.text(.095,y,"—",va="center",color=NEUTRAL)
    key=ax(f,22,130.4,65,5,mute=True)
    key.set(xlim=(0,65),ylim=(0,5))
    swatches(key,2.5,[(0,"U-CAN 5-fold",FIVE_FOLD),(32,"TCGA",NAVY)])
    note(f,56,82.8,"Cohen’s κ",ha="center",size=7)


def composition(f,t):
    panel(f,94,137,"c")
    a=ax(f,96,87.5,81,40)
    a.set(xlim=(-40,101.5),ylim=(-1.15,11.8),yticks=[],xticks=[0,25,50,75,100])
    a.spines["left"].set_visible(False)
    modes=("Original","5-fold","TCGA")
    for i,m in enumerate((*PROG,"CMScaller native FDR")):
        ext,cv=(one(t,model=m,reference=r) for r in REFERENCES)
        y=10.7-i*3.15
        a.text(-39,y-.93,SHORT[m] if m in PROG else "CMS (FDR)",weight="bold",va="center")
        for j,(label,raw) in enumerate(zip(modes,(ext.original_label_counts,cv.target_label_counts,ext.target_label_counts))):
            counts=json.loads(raw)
            assert sum(counts.values())==ext.eligible_n
            seq=("0","1") if m in PROG else ("0","1","2","3","-1")
            colors=(NAVY_LT,NAVY) if m in PROG else CMS_COLORS
            yj=y-.94*j
            a.text(-1.8,yj,label,va="center",ha="right")
            offset=0
            for k,color in zip(seq,colors):
                width=100*counts.get(k,0)/ext.eligible_n
                if width:
                    a.barh(yj,width,left=offset,height=.73,color=color,ec="white",lw=.25)
                offset+=width
    key=ax(f,105,130.4,73,5,mute=True)
    key.set(xlim=(0,73),ylim=(0,5))
    swatches(key,2.5,[(0,"Low",NAVY_LT),(10.6,"High",NAVY),
        *[(23+10.5*i,f"CMS{i+1}" if i<4 else "NA",c) for i,c in enumerate(CMS_COLORS)]],w=1.9)
    note(f,153.4,80.3,"Eligible patients (%)",ha="center",size=7)


def endpoint(f,x,tag,title,source,t):
    panel(f,x,75.5,tag)
    note(f,x+6,72.4,title,weight="bold",size=7.5)
    a=frame(ax(f,x+22,11.5,23,50.6),(-.175,.175),(11.5,62.1),[-.15,0,.15],left=False)
    a.axvline(0,color=NEUTRAL,ls="--",lw=.65)
    for dx,lab in [(50,"n"),(72,"Δ (95% CI)")]:
        note(f,x+dx,65.1,lab,ha="center",weight="bold")
    assert sub(source,model="PDSclassifier",input_type=CLIN).delta_auc2.eq(0).all()
    for j,ref in enumerate(REFERENCES):
        high=60.2-25*j
        note(f,x,high+3.3,"TCGA reference" if j==0 else "U-CAN 5-fold",size=6.5,weight="bold")
        for i,m in enumerate(MODELS):
            y=high-4.05*i
            row=one(t,model=m,reference=ref)
            note(f,x,y,SHORT[m])
            clin=one(source,model=m,reference=ref,input_type=CLIN)
            assert int(clin.paired_analysis_n)==int(row.joint_called)
            raw=maybe(source,model=m,reference=ref,input_type=RAW)
            if raw is None or not np.isfinite(raw.delta_auc2):
                raw=maybe(source,model=m,reference=ref,input_type=BINARY)
            for value,step,col in [(clin,.62,NAVY),(raw,-.62,RAW_SCORE)]:
                if value is not None:
                    marker(a,value.delta_auc2,y+step,value.delta_lo95,value.delta_hi95,col,size=2.9)
            note(f,x+50,y,str(int(clin.paired_analysis_n)),ha="center")
            note(f,x+86,y,f"{signed(clin.delta_auc2)} [{signed(clin.delta_lo95)},{signed(clin.delta_hi95)}]",ha="right")
    note(f,x+33.5,5.5,"ΔAUC2",ha="center",size=7)


def build():
    f=make("3",205)
    t=data("T2")
    pairs(f)
    agreement(f,t)
    composition(f,t)
    endpoint(f,5,"d","3-yr recurrence",sub(data("3"),record_set="paired_reference_AUC2"),t)
    endpoint(f,93,"e","3-yr composite RFS",sub(data("S4"),record_set="paired_reference_AUC2"),t)
    point_key(f,76,[(126,"Clinical + label",NAVY),(151,"Raw score / label",RAW_SCORE)])
    return f


if __name__=="__main__":
    export(build())
