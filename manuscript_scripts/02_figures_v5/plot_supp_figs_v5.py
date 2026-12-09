"""Four supplementary checks using locked summaries and granular fixtures."""
from pub_style_v5 import *
from matplotlib.lines import Line2D
from v5_evidence import RFS_MODES,RFS_MODELS,clinical,marginal_rfs_auc,same,seeds
import sys


def log_axis(f,rect,xlim,ylim,ticks):
    a=frame(ax(f,*rect),xlim,ylim,ticks,left=False)
    a.set_xscale("log")
    a.set(xticks=ticks,xticklabels=[str(x).removesuffix(".0") for x in ticks])
    a.minorticks_off()
    return a


def cohort_flow(f,d):
    panel(f,5,201.4,"a")
    a=ax(f,5,152,165,44,mute=True)
    a.set(xlim=(0,165),ylim=(0,44))
    den=sub(d,record_set="patient_denominator")
    _,(full,stage,biopsies,surgical)=clinical()
    eligible=int(one(den,cohort="UCAN",stratum="II+III",scope="eligible").n)
    before=one(den,cohort="TCGA",scope="STAR_primary_before_PFI_filter")
    after=one(den,cohort="TCGA",model="historical_93_reconciliation")
    geo=one(den,cohort="GSE241101")

    def node(x,y,w,h,label):
        box(a,x,y,w,h,"white",edge=NEUTRAL)
        a.text(x+w/2,y+h/2,label,ha="center",va="center",size=6.5,linespacing=1.1)

    def arrow(x1,y1,x2,y2):
        a.annotate("",(x2,y2),(x1,y1),arrowprops=dict(arrowstyle="-|>",lw=.7,color=INK,shrinkA=0,shrinkB=.6))

    a.text(0,38.5,"U-CAN",weight="bold",va="center")
    for i,(n,l) in enumerate(zip((full,stage,surgical,eligible),("Total","Stage II/III","Surgical specimens","Strictly eligible"))):
        x=21+35*i
        node(x,34,28,9,f"{n:,}\n{l}")
        if i:
            arrow(x-7,38.5,x,38.5)
    for x,n,label in [(56.5,biopsies,"biopsies"),(91.5,surgical-eligible,"outside criteria")]:
        node(x,22.5,27,6,f"{n} {label}")
        arrow(x+13.5,34,x+13.5,28.5)
    a.text(0,16.5,"TCGA",weight="bold",va="center")
    a.text(0,4.6,"GSE241101",weight="bold",va="center")
    previous=None
    for x,label in [(21,f"{int(before.n)}  STAR II/III"),(58,f"{int(before.n_with_pfi)}  PFI-evaluable"),
                    (97,f"{int(after.pfi_events_anytime)}  PFI events overall"),(135,f"{int(after.pfi_events_3yr)}  by day 1,095")]:
        node(x,13,28,7,label)
        if previous is not None:
            arrow(previous+28,16.5,x,16.5)
        previous=x
    for i,(n,name) in enumerate(((geo.n,"patients"),(geo.tumors,"primary tumors"),(geo.regions,"regions"))):
        x=21+i*37
        node(x,1.1,28,7,f"{int(n)}  {name}")
        if i:
            arrow(x-9,4.6,x,4.6)


def s1():
    f=make("S1",207)
    d=data("S1")
    cohort_flow(f,d)
    panel(f,5,147.2,"b")
    note(f,12,143.7,"PDSclassifier v1.0.1",weight="bold",size=7)
    panel(f,89,147.2,"c")
    note(f,96,143.7,"ColoGuidePro",weight="bold",size=7)
    panel(f,5,72.5,"d")
    note(f,12,69,"PIANOS (TCGA)",weight="bold",size=7)

    kernel=sub(d,record_set="PDS_kernel_diagnostics",comparison="nearest_any_pair")
    a=frame(ax(f,23,106,24,24),(0,440),(-.5,2.5),[0,200,400],left=False)
    b=log_axis(f,(52.7,106,31.8,24),(1e-68,1),(-.5,2.5),[1e-60,1e-40,1e-20,1])
    b.set_xticklabels(["1e−60","1e−40","1e−20","1e0"])
    assert a.get_xlim()==(0,440) and b.get_xlim()==(1e-68,1)
    note(f,36,134.5,"Scaled distance",ha="center",weight="bold")
    note(f,67,134.5,"RBF similarity",ha="center",weight="bold")
    point_key(f,143.7,[(46,"Pre-ComBat",ORANGE_MID),(64,"Post-ComBat",ORANGE)])
    for i,c in enumerate(("UCAN","TCGA","GSE241101")):
        pre=one(kernel,cohort=c,stage="before_ComBat")
        post=one(kernel,cohort=c,stage="after_ComBat")
        y=2-i
        note(f,5,106+24*(y+.5)/3,{"UCAN":"U-CAN","GSE241101":"GSE"}.get(c,c))
        for target,k in ((a,"scaled_distance_median"),(b,"median_max_similarity")):
            marker(target,pre[k],y+.13,np.nan,np.nan,ORANGE_MID,size=3.55)
            marker(target,post[k],y-.13,np.nan,np.nan,ORANGE,size=3.55)
    demo=one(d,record_set="PDS_demo_and_release_calls",cohort="AUTHOR_DEMO")
    a=ax(f,23,81,58,16)
    tags=("PDS1","PDS2","PDS3","Mixed")
    v=[int(demo[k]) for k in tags]
    a.bar(range(4),v,color=[ORANGE_LT,ORANGE,ORANGE_LT,NEUTRAL],width=.63)
    a.set(ylim=(0,max(v)+16),xticks=range(4),xticklabels=tags,yticks=[])
    a.spines["left"].set_visible(False)
    for i,n in enumerate(v):
        a.text(i,n+2.85,str(n),ha="center",va="bottom")
    note(f,5,91,f"Demo\n(n = {int(demo.n)})",weight="bold",linespacing=1)

    c=sub(d,record_set="ColoGuidePro_seven_gene_evidence")
    low=float(c[["UCAN_hr_lo95","TCGA_hr_lo95","author_univariate_HR"]].min().min())
    high=float(c[["UCAN_hr_hi95","TCGA_hr_hi95","author_univariate_HR"]].max().max())
    forest=log_axis(f,(114,81,54,51),(min(.24,low*.93),max(4.1,high*1.05)),(-.6,6.65),[.25,.5,1,2,4])
    forest.axvline(1,lw=.65,ls="--",color=NEUTRAL)
    series=(("author_univariate_HR",None,None,NEUTRAL),
            ("UCAN_hazard_ratio","UCAN_hr_lo95","UCAN_hr_hi95",NAVY),
            ("TCGA_hazard_ratio","TCGA_hr_lo95","TCGA_hr_hi95",NAVY_MID))
    for i,z in enumerate(c.to_dict("records")):
        y=6-i
        forest.text(-.035,y,z["gene"],transform=forest.get_yaxis_transform(),ha="right",va="center")
        for j,(mid,lo,hi,col) in enumerate(series):
            marker(forest,z[mid],y+.23-.23*j,z[lo] if lo else np.nan,z[hi] if hi else np.nan,
                   col,size=3)
    for x,l,col in [(96,"● Sveen 2012",NEUTRAL),(121,"● U-CAN III",NAVY),(145,"● TCGA III",NAVY_MID)]:
        note(f,x,136.5,l,color=col)
    note(f,142,73.5,"Univariate HR (95% CI)",ha="center",size=7)

    pp=sub(d,record_set="PIANOS_TCGA_aggregate")
    orig=one(pp,scope="author all-stage")
    local=one(pp,scope="all matched primary",endpoint="PFI")
    risk=(100*orig.high_fraction,100*local.prediction_high/local.prediction_n)
    vals=[(orig,"Published DFS"),*[(one(pp,scope="all matched primary",endpoint=ep),"Rebuilt "+ep)
                                  for ep in ("OS","DFI","PFI")]]
    a=frame(ax(f,28,22,47,33),(0,55),(-.5,1.5),[0,25,50],left=False)
    for i,(value,label,high,n,col) in enumerate(zip(risk,("Published","Rebuilt"),(orig.high,local.prediction_high),
            (orig.n,local.prediction_n),(NEUTRAL,NAVY))):
        y=1-i
        a.barh(y,value,height=.29,color=col)
        a.text(value-1.3,y,f"{value:.1f}%",ha="right",va="center",color="white")
        note(f,5,22+33*(y+.5)/2,label)
        note(f,84,22+33*(y+.5)/2,f"{int(high)}/{int(n)}",ha="right")
    note(f,51.5,13.5,"Predicted high-risk share (%)",ha="center",size=7)
    b=log_axis(f,(116,22,43,33),(.48,20),(-.5,3.5),[.5,1,2,5,10,20])
    b.axvline(1,color=NEUTRAL,lw=.65,ls="--")
    for i,(z,label) in enumerate(vals):
        y=3-i
        note(f,93,22+33*(y+.5)/4,label)
        marker(b,z.hazard_ratio,y,z.hr_lo95,z.hr_hi95,NEUTRAL if i==0 else NAVY,size=3.4)
        note(f,169,22+33*(y+.5)/4,f"n = {int(z.n)}",ha="right")
    note(f,137.5,13.5,"Endpoint-specific HR (95% CI)",ha="center",size=7)
    return f


def s2():
    f=make("S2",164)
    d=data("S2")
    panel(f,5,160,"a")
    raw=sub(d,record_set="phase1_batch_perturbation",cohort="TCGA")
    for x,w,maxi,ticks,models,label in [
        (28,50,5.7,[0,2,4],PROG,"Absolute vote drift (votes)"),
        (109,58,.124,[0,.04,.08,.12],("CMScaller","PDSclassifier"),"Absolute drift (native score units)"),
    ]:
        a=frame(ax(f,x,119,w,28),(-maxi*.04,maxi),(-.5,len(models)-.45),ticks,label,left=False)
        for i,m in enumerate(models[::-1]):
            z=sub(raw,model=m).dropna(subset=["score_drift"]).sort_values("score_drift")
            a.text(-.035,(i+.5)/(len(models)+.05),display(m),transform=a.transAxes,ha="right",va="center")
            col=STEEL_BLUE
            a.boxplot(z.score_drift,positions=[i],widths=.4,orientation="horizontal",manage_ticks=False,
                whis=(0,100),showfliers=False,patch_artist=True,boxprops=dict(facecolor=mix(col,.18),edgecolor=col,lw=.75),
                medianprops=dict(color=col,lw=1),whiskerprops=dict(color=col,lw=.7),capprops=dict(color=col,lw=.7))
    note(f,78,154,"TCGA",ha="center",weight="bold")
    panel(f,6.4,100,"b")
    note(f,13.4,96.7,"CMScaller (B = 30)",weight="bold",size=7)
    point_key(f,96.7,[(101,"Nearest class","#64748B"),(127,"Native FDR <0.05","#C8552E")])
    q=sub(d,record_set="cms_gate_bridge",batch_size=30)
    ci=sub(data("2"),batch_size=30)
    order=["random","purity_low","purity_high","msi_pure_mss","msi_enriched_40","stage_II_80","stage_III_80",
           "purity_low_vs_high","pure_mss_vs_msi_40","stage_II80_vs_III80"]
    labels=["Random","Low purity","High purity","Pure MSS","40% MSI-H","Stage II enriched","Stage III enriched",
            "Low vs high purity","MSS vs MSI-H mix","Stage II vs III"]
    lookup=dict(zip(order,labels))
    rows=[]
    for yy,co in [(81,"UCAN"),(39.5,"TCGA")]:
        note(f,6.4,yy+4.6,"U-CAN" if co=="UCAN" else co,weight="bold")
        for j,case in enumerate(order):
            z=maybe(q,cohort=co,scenario=case)
            if z is not None:
                # Pack the frozen cohort rows without leaving holes for unavailable scenarios.
                y=yy-3.75*sum(maybe(q,cohort=co,scenario=k) is not None for k in order[:j])
                rows.append((y,z))
                note(f,6.4,y,lookup[case])
    for x,title,key in [(46,"Hard flip","class_flip"),(89,"Call-state change","unclassified_transition"),(132,"Any change","any_disagreement")]:
        a=frame(ax(f,x,13,36,74),(-2.5,44),(13,87),[0,10,20,30,40],left=False)
        row_bands(a,[y for y,_ in rows],1.76)
        note(f,x+18,91,title,weight="bold",ha="center")
        for y,z in rows:
            for suffix,model,offset,col in [("_nearest","CMScaller",.64,"#64748B"),
                                            ("_FDR_gate","CMScaller native FDR",-.64,"#C8552E")]:
                interval=one(ci,model=model,cohort=z.cohort,scenario=z.scenario)
                value=z[key+suffix]
                same(value,interval[key])
                marker(a,100*value,y+offset,100*interval[key+"_lo95"],100*interval[key+"_hi95"],col,size=2.55)
    note(f,107,5.6,"Changed predictions (%)",ha="center",size=7)
    return f


def s3():
    f=make("S3",181)
    d=data("S3")
    panel(f,5,176.2,"a")
    panel(f,91,176.2,"b")
    panel(f,5,87,"c")
    m=sub(d,record_set="ordered_repeat_precision",metric="hard_flip")
    assert len(m)==18 and m.first_half_mean.notna().all()
    sc=ax(f,17.5,111.5,63,50.2)
    sc.set(xlim=(3.7,36),ylim=(3.7,36),xticks=[5,15,25,35],yticks=[5,15,25,35])
    sc.grid(color=GRID,lw=.5)
    sc.set_xlabel("First-half hard flips (%)")
    sc.set_ylabel("Second-half hard flips (%)")
    sc.plot([4,35],[4,35],lw=.7,ls="--",color=NEUTRAL)
    point_key(f,168.9,[(29,"PIANOS",NAVY),(47,"CMS / CRIS",ORANGE)])
    for z in m.itertuples():
        marker(sc,100*z.first_half_mean,100*z.second_half_mean,np.nan,np.nan,model_color(z.model),size=4.0)
    delta,_=seeds()
    maximum=delta.max().max()
    a=frame(ax(f,105,111.5,62.4,50.2),(-.0025,.042),(-.65,9.65),[0,.01,.02,.03,.04],left=True)
    a.set(yticks=range(10),yticklabels=["Ref",*[str(i) for i in range(2,11)]])
    a.tick_params(axis="y",pad=1.8)
    a.invert_yaxis()
    anchor_color="#4A77A5"
    range_color="#E8A895"
    a.axvline(maximum,color=ORANGE,ls="--",lw=.55)
    for i,z in enumerate(delta.to_numpy()):
        a.plot([0,z.max()],[i,i],lw=.8,color=range_color,zorder=2)
        jitter=(np.remainder(np.arange(len(z))*.61803398875,1)-.5)*.61
        a.scatter(z,i+jitter,s=12,color=anchor_color,alpha=.72,linewidths=0,zorder=3)
    handles=[Line2D([],[],ls="none",marker="o",ms=3.3,color=anchor_color,label="Anchors"),
             Line2D([],[],lw=.8,color=range_color,label="Range"),
             Line2D([],[],lw=.55,ls="--",color=ORANGE,label="Maximum")]
    f.legend(handles=handles,ncol=3,loc="center",bbox_to_anchor=pos(f,135.8,168.9)[:2],
             handlelength=1.15,columnspacing=.7)
    note(f,136,103.9,"|ΔFDR| vs reference seed",ha="center",size=7)
    c=sub(d,record_set="instability_CIF")
    hi=max(40,5*np.ceil(100*c.hi95_wilson.max()/5))
    for i,model in enumerate(PROG):
        x=6+55.05*i
        note(f,x,76,model,weight="bold")
        a=frame(ax(f,x+23,12,29,57),(-1,hi),(0,9),[0,20,40] if hi<60 else [0,20,40,60],left=False)
        gro=["frequent_class_flip","stable_high","stable_low"]
        shades=(ORANGE,NAVY,GREEN)
        for j,gr in enumerate(gro):
            for k,t in enumerate([15,20,25]):
                rr=one(c,model=model,group=gr,threshold_percent=t)
                yy=8.5-j*3-k
                a.text(-.07,yy,f"{t}%  ·  {int(rr.n)}",transform=a.get_yaxis_transform(),
                       ha="right",va="center",size=6.5,color=shades[j])
                marker(a,100*rr.cif_1095,yy,100*rr.lo95_wilson,100*rr.hi95_wilson,shades[j],size=3.4)
    for x,label,col in [(63,"Unstable",ORANGE),(86,"Stable high",NAVY),(110,"Stable low",GREEN)]:
        note(f,x,84,"● "+label,color=col)
    note(f,88,5.6,"3-yr CIF (%)",ha="center",size=7)
    return f


def s4():
    f=make("S4",207)
    d=data("S4")
    orig=sub(d,record_set="clinical_original_scope",adjusted=True)
    panel(f,5,203,"a")
    panel(f,5,104,"b")
    note(f,12,199.5,"U-CAN composite RFS",weight="bold",size=7)
    note(f,12,100.5,"TCGA stage II/III PFI",weight="bold",size=7)
    h=frame(ax(f,31,119,48,58.5),(.23,8.5),(0,6),[.25,.5,1,2,4,8],"Adjusted HR (95% CI)",left=False)
    h.set_xscale("log")
    h.set(xticks=[.25,.5,1,2,4,8],xticklabels=["0.25","0.5","1","2","4","8"])
    h.minorticks_off()
    h.axvline(1,color=NEUTRAL,lw=.65,ls="--")
    models=[(m,"high",m) for m in PROG]+[("CMScaller",f"class_CMS{k}",f"CMS{k} vs CMS1") for k in range(2,5)]
    modes=RFS_MODES
    colors=("#7A8694","#5B8DBE","#1F4E79")
    rows=[5.5-i for i in range(6)]
    row_bands(h,rows,.47)
    for delay,(where,stem,lab) in enumerate(models):
        y=5.5-delay
        h.text(-.025,y,lab,transform=h.get_yaxis_transform(),ha="right",va="center",size=6.5)
        for j,mode in enumerate(modes):
            z=one(orig,model=where,cohort="UCAN",mode=mode)
            marker(h,z[f"{stem}_HR"],y+.23-j*.23,z[f"{stem}_HR_lower95"],z[f"{stem}_HR_upper95"],
                   colors[j],size=3.25)
    note(f,55,181.2,"Mode-specific RFS HR",ha="center",weight="bold")
    mode_legend=[Line2D([],[],ls="none",marker="o",ms=3.4,color=color,label=label)
                 for label,color in zip(("Original","U-CAN 5-fold","TCGA"),colors)]
    f.legend(handles=mode_legend,loc="center",bbox_to_anchor=pos(f,100,190.3)[:2],
             ncol=3,handlelength=1.25,columnspacing=1.4)
    a=frame(ax(f,113,119,56,58.5),(.53,.73),(0,5),[.55,.60,.65,.70],"Apparent AUC2",left=False)
    row_bands(a,(4.5,3.5,2.5,1.5,.5),.47)
    note(f,141,181.2,"Mode-specific apparent RFS AUC2",ha="center",weight="bold")
    estimates=marginal_rfs_auc()
    for i,m in enumerate(RFS_MODELS):
        y=4.5-i
        name="CMScaller nearest" if m=="CMScaller" else m
        a.text(-.024,y,display(name),transform=a.get_yaxis_transform(),ha="right",va="center",size=6.5)
        for mode,offset,color in zip(modes,(.235,0,-.235),colors):
            z=one(estimates,model=m,mode=mode)
            marker(a,z.auc2,y+offset,np.nan,np.nan,color,size=3.25)
    rendered=[line.get_xdata()[0] for line in a.lines if line.get_marker()=="o"]
    np.testing.assert_array_equal(rendered,estimates.auc2.to_numpy())

    orig=sub(orig,cohort="TCGA")
    labels=[
        *((m,"high","High vs low") for m in (*PROG,"3-GPS","Chen 16-GP")),
        ("iCMS.SSC","class_i3","i3 vs i2"),
        *(("CRIS k-TSP",f"class_CRIS{k}",f"{k} vs A") for k in "BCDE"),
        *(("CMScaller",f"class_CMS{k}",f"CMS{k} vs CMS1") for k in range(2,5)),
        *(("CMScaller native FDR",f"class_CMS{k}",f"CMS{k} vs CMS1") for k in range(2,5)),
    ]
    gathered=[one(orig,model=m) for m,_,_ in labels]
    highs=[z[stem+"_HR_upper95"] for z,(_,stem,_) in zip(gathered,labels) if stem and pd.notna(z[stem+"_HR_upper95"])]
    lows=[z[stem+"_HR_lower95"] for z,(_,stem,_) in zip(gathered,labels) if stem and pd.notna(z[stem+"_HR_lower95"])]
    limits=min(.42,min(lows)*.91),max(3.6,max(highs)*1.06)
    n_rows=len(labels)
    hm=frame(ax(f,65,12,59,73),limits,(0,n_rows),[.5,1,2],"Adjusted HR (95% CI)",left=False)
    hm.set_xscale("log")
    hm.set(xticks=[.5,1,2,4],xticklabels=["0.5","1","2","4"],xlim=limits)
    hm.minorticks_off()
    hm.axvline(1,lw=.65,ls="--",color=NEUTRAL)
    for x,l in ((5,"Implementation"),(35,"Contrast"),(131,"n"),(148,"AUC2"),(165.7,"C-index")):
        note(f,x,90,l,weight="bold",ha="left" if x<40 else "center")
    prior=None
    for i,((m,stem,lab),z) in enumerate(zip(labels,gathered)):
        y=n_rows-.5-i
        yy=12+73*y/n_rows
        if m!=prior:
            label="CMS (nearest)" if m=="CMScaller" else display(m)
            note(f,5,yy,label)
            for x,value in [(131,f"{int(z.n)}"),(148,fmt(z.source_marginal_apparent_auc2)),(165.7,fmt(z.c_index))]:
                note(f,x,yy,value,ha="center")
        note(f,35,yy,lab)
        marker(hm,z[stem+"_HR"],y,z[stem+"_HR_lower95"],z[stem+"_HR_upper95"],NAVY,size=3.5)
        prior=m
    return f


BUILD={"S1":s1,"S2":s2,"S3":s3,"S4":s4}
if __name__=="__main__":
    for part in sys.argv[1:] or BUILD:
        export(BUILD[part]())
