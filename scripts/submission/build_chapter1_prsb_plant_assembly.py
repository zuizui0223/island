"""Render a plant-side PRSB author-review candidate from immutable aggregates.

No original biological rows, new fits, outcome selection, permission changes,
or final author approval. The parent focused archive remains unchanged.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "submission/prsb_current/plant_assembly"
QA = ROOT / "research/chapter1_fd_integration_20261125/review_qa"
sys.path.insert(0, str(QA))
from verify_focused_archive import read_archive
from verify_focused_archive import verify as verify_parent

MAIN = "MANUSCRIPT_PLANT_ASSEMBLY_AUTHOR_EDITING.md"
SI = "SUPPLEMENTARY_INFORMATION_PLANT_ASSEMBLY_AUTHOR_EDITING.md"
PARENT_MAIN = "BLINDED_WORKING/MANUSCRIPT_FOCUSED_AUTHOR_EDITING.md"
PARENT_SI = "BLINDED_WORKING/SUPPLEMENTARY_INFORMATION_FOCUSED_AUTHOR_EDITING.md"
REGIONS = ["northern_midlatitude", "northern_high_latitude", "tropical", "southern_extratropical"]
REGION_LABELS = ["North mid", "North high", "Tropical", "South extra"]
PAIR_NAMES = ["plain_colour", "generalized_form", "actinomorphic_symmetry", "shallow_open_tube"]
PAIR_LABELS = dict(zip(PAIR_NAMES, ["Colour", "Form", "Symmetry", "Depth"]))
PAIRS = [(a,b) for i,a in enumerate(PAIR_NAMES) for b in PAIR_NAMES[i+1:]]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def blob(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def replace_edits(text, edits):
    for edit in edits:
        require(text.count(edit["original"]) == 1, "ambiguous edit anchor")
        text = text.replace(edit["original"], edit["replacement"], 1)
    return text


def section(text, start, end):
    return text[text.index(start):text.index(end, text.index(start))]


def verify_text(files):
    plan = json.loads((SOURCE / "EDIT_PLAN.json").read_text())
    oldmain, oldsi = files[PARENT_MAIN], files[PARENT_SI]
    require(blob(oldmain) == plan["parent_main_blob"], "parent main source")
    require(blob(oldsi) == plan["parent_si_blob"], "parent SI source")
    main, si = (SOURCE / MAIN).read_text(), (SOURCE / SI).read_text()
    require(main == replace_edits(oldmain.decode(), plan["main_edits"]), "main audited edits")
    require(si == replace_edits(oldsi.decode(), plan["si_edits"]), "SI audited edits")
    require(section(si, "# Appendix S12.", "# Appendix S13.") ==
            section(oldsi.decode(), "# Appendix S12.", "# Appendix S13."), "S12 unchanged")
    require(main[main.index("## References"):] == oldmain.decode()[oldmain.decode().index("## References"):],
            "references and data statement unchanged")
    body = section(main, "## Introduction", "## References")
    abstract = section(main, "## Abstract", "**Keywords:**").split("\n",1)[1]
    require(len(body.split()) == plan["body_words"] == 4709, "body length")
    require(len(abstract.split()) == plan["abstract_words"] == 185, "abstract length")
    cited = [int(n) for m in re.finditer(r"\[(\d+(?:,\d+)*)\]",body) for n in m[1].split(",")]
    require(list(dict.fromkeys(cited)) == list(range(1,35)), "reference order")
    require(all(plan[k] is False for k in ("new_empirical_fit","author_approval","ready_to_submit")),
            "author-only status")
    return main,si,plan


def table_csv(files, name):
    return list(csv.DictReader(io.StringIO(files["BLINDED_WORKING/AGGREGATE_RESULTS/"+name].decode())))


def md_rows(si, title, stop):
    text = section(si, title, stop)
    return [[v.strip() for v in row.strip("|").split("|")] for row in text.splitlines() if row.startswith("|")][2:]


def num(v):
    return float(str(v).replace("−","-"))


def near(a,b,tol=1e-7):
    require(math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol),f"arithmetic: {a} != {b}")


def source_data(files, si):
    conditioning = [r for r in table_csv(files,"Table_S8b_reproductive_conditioning.csv") if r["scope"]=="all_recorded"]
    keys=[("whole_flora","min2"),("whole_flora","complete3"),("whole_flora","SC"),("whole_flora","autonomy"),
          ("pair_carriers","min2"),("pair_carriers","complete3"),("pair_carriers","SC"),("pair_carriers","autonomy")]
    require(len(conditioning)==8 and {(r["roster"],r["score"]) for r in conditioning}==set(keys),"S8b roster")
    ordered=[next(r for r in conditioning if (r["roster"],r["score"])==k) for k in keys]
    require(sum(r["status"]=="fit" for r in ordered)==7,"S8b fitted count")
    sc,aut=ordered[-2:]
    require(int(sc["islands"])==188 and int(aut["islands"])==106,"S8b carrier counts")
    near(sc["adjusted_beta"],.02463,5e-6)
    near(aut["adjusted_beta"],.02089,5e-6)
    for i in [2,3,6,7]:
        require(num(ordered[i]["joint_sensitivity_low"])>0 and num(ordered[i]["holm_family_p"])<.05,
                "S8b atomic support")
    require(num(ordered[0]["joint_sensitivity_low"])<0,"S8b min2 sensitivity crosses zero")

    cov=md_rows(si,"### Table S9b. Joint morphology contrasts","Broad radial-deep block interval")
    require(len(cov)==5,"S9b rows")
    cov_out=[]
    for label,n,joint,total,between,within in cov:
        row={"pair":label,"islands":int(n),"joint_pp":num(joint),"covariance_pp":num(total),
             "between_pp":None if between=="—" else num(between),
             "within_pp":None if within=="—" else num(within)}
        if row["between_pp"] is not None:
            near(row["between_pp"]+row["within_pp"],row["covariance_pp"],.0011)
        cov_out.append(row)
    require(cov_out[0]=={"pair":"Tropical radial × deep","islands":666,"joint_pp":10.989,
                         "covariance_pp":4.018,"between_pp":4.057,"within_pp":-.039},"S9b focal row")
    factor=md_rows(si,"### Table S9c. Climate-disjoint radial-deep factorization","In the original mode-specific conditional cohort")
    require(len(factor)==3,"S9c rows")
    factors=[]
    for region,n,total,depth,symmetry in factor:
        row={"region":region,"islands":None if n=="—" else int(n),"joint_pp":100*num(total),
             "depth_pp":100*num(depth),"conditional_symmetry_pp":100*num(symmetry)}
        near(row["depth_pp"]+row["conditional_symmetry_pp"],row["joint_pp"],.00002)
        factors.append(row)
    require([r["islands"] for r in factors]==[264,201,None],"S9c cohorts")
    for k in ("joint_pp","depth_pp","conditional_symmetry_pp"):
        near(factors[1][k]-factors[0][k],factors[2][k],.00002)

    joint=table_csv(files,"Table_S13d_joint_prediction_all_panels.csv")
    strict=[r for r in joint if r["scope"]=="strict"]
    require(len(joint)==120 and len(strict)==24,"S13d roster")
    gains=[]
    partition=[]
    for pair in PAIRS:
        for region in REGIONS:
            matches=[r for r in strict if json.loads(r["pair"])==list(pair) and r["region"]==region]
            require(len(matches)==1,"S13d unique panel")
            r=matches[0]
            d={"pair":list(pair),"region":region,"islands":int(r["islands"]) if r["islands"] else None,
               "status":r["status"],"brier":None,"log_loss":None,
               "both_fixed_fold_lower_positive":False,"slope_error_gain":None}
            if r["status"]=="fit":
                g=json.loads(r["gains"])
                d.update(brier=g["block_equal_mean"][0],log_loss=g["block_equal_mean"][1],
                         both_fixed_fold_lower_positive=all(z[0]>0 for z in g["fixed_fold_range_025_975"][:2]),
                         slope_error_gain=json.loads(r["slope_audit"])["association"]["absolute_slope_error_gain"])
                if pair==("plain_colour","actinomorphic_symmetry"):
                    q=json.loads(r["stratified_or"])["matched_independence"]
                    vals={}
                    for metric in ("profile_squared_error","log_loss"):
                        arr=q["metrics"][metric]["block_equal_mean"]
                        near(arr[0]+arr[1],arr[2],1e-10)
                        vals[metric]=arr
                    partition.append({"region":region,"islands":d["islands"],"brier_components":vals["profile_squared_error"],
                                      "log_loss_components":vals["log_loss"],
                                      "genus_equal_joint_increment_brier":q["genus_equal_proper_score_gains"][0][1],
                                      "association_slope":q["slope_audit"]["association"]})
            gains.append(d)
    fit=[r for r in gains if r["status"]=="fit"]
    require(len(fit)==19 and sum(r["brier"]>0 and r["log_loss"]>0 for r in fit)==13,"S13d two-score support")
    require(sum(r["both_fixed_fold_lower_positive"] for r in fit)==10,"S13d lower ranges")
    require(sum(r["slope_error_gain"]>0 for r in fit)==9,"S13d slope support")
    require([r["islands"] for r in partition]==[1440,161,610,135],"S13b colour-symmetry roster")
    require(all(min(r["brier_components"][:2]+r["log_loss_components"][:2])>0 for r in partition),
            "S13b four-region gains")
    require(sum(r["genus_equal_joint_increment_brier"]<0 for r in partition)==3,"S13b genus-equal limit")
    require(sum(r["association_slope"]["observed"]*r["association_slope"]["predicted"][-1]<0 for r in partition)==3,
            "S13b association slope sign limit")
    return {"S8b":{"scope":"all_recorded","rows":ordered},
            "S9b":{"units":"percentage points","rows":cov_out},
            "S9c":{"units":"percentage points","rows":factors},
            "S13d":{"strict_panels":gains,"colour_symmetry_matched_fallback":partition,
                     "fitted":19,"both_scores_improved":13,"both_lower_ranges_positive":10,"association_slope_improved":9},
            "claim_limit":"Archived aggregate display only. Distinct cohorts, conditioning and weighting estimands; no empirical refit or causal interpretation."}


def make_figures(data, main_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9.2,"axes.titlesize":10.4,
                         "axes.titleweight":"bold","axes.spines.top":False,"axes.spines.right":False,
                         "pdf.fonttype":42,"axes.labelsize":9.1,"legend.fontsize":8.1})
    navy="#224c68"; blue="#397fa4"; orange="#c78c3c"; gray="#737b80"
    def save(fig, ident, title):
        fig.canvas.draw()
        bbox=fig.get_tightbbox(fig.canvas.get_renderer())
        width,height=fig.get_size_inches()
        require(bbox.x0>=.015 and bbox.y0>=.015 and bbox.x1<=width-.015
                and bbox.y1<=height-.015, "figure content outside safe margins")
        p=main_dir/f"Figure_{ident}.pdf"
        fig.savefig(p,format="pdf",metadata={"Author":"Anonymous","Title":title,"Creator":"Archived aggregate figure renderer"})
        plt.close(fig)

    fig=plt.figure(figsize=(8.4,7.2))
    a=fig.add_axes([.32,.56,.65,.36])
    b=fig.add_axes([.18,.15,.34,.25])
    c=fig.add_axes([.66,.15,.30,.25])
    a.set_title("A   Symmetry–depth contrast after reproductive conditioning",loc="left")
    cond=data["S8b"]["rows"]
    labs=[]
    for i,r in enumerate(cond):
        labs.append(("Whole flora" if r["roster"]=="whole_flora" else "Paired carriers")+
                    " · "+{"min2":"≥2 traits","complete3":"3 traits","SC":"SC","autonomy":"Autonomy"}[r["score"]]+
                    f" (n={r['islands']})")
        if r["status"]!="fit":
            a.text(.004,i,"Not fitted",va="center",color=gray,fontsize=8.7)
            continue
        base,est=num(r["same_mask_unadjusted_beta"]),num(r["adjusted_beta"])
        low,high=num(r["ci_low"]),num(r["ci_high"])
        jl,jh=num(r["joint_sensitivity_low"]),num(r["joint_sensitivity_high"])
        a.plot([jl,jh],[i,i],ls=(0,(3,2)),color=gray,lw=1.3)
        a.plot([low,high],[i,i],color=navy,lw=2.1)
        a.scatter([base],[i],facecolors="white",edgecolors=orange,marker="D",s=34,zorder=4)
        a.scatter([est],[i],color=navy,s=32,zorder=5)
    a.set_yticks(range(len(cond)),labs);a.invert_yaxis();a.axvline(0,color="#999999",lw=.8)
    a.set_xlabel("Paired difference in isolation slopes (proportion per unit raw log distance)")
    a.set_xlim(-.022,.055);a.grid(axis="x",alpha=.15)
    a.legend(handles=[Line2D([],[],marker="D",markerfacecolor="white",markeredgecolor=orange,ls="",label="Matched baseline"),
                      Line2D([],[],marker="o",color=navy,lw=2,label="Adjusted, 95% interval"),
                      Line2D([],[],color=gray,ls="--",label="Joint sensitivity range")],
             loc="lower center",bbox_to_anchor=(.5,.445),bbox_transform=fig.transFigure,ncol=3,frameon=False)
    v=data["S9b"]["rows"][:3]
    y=np.arange(3)
    b.set_title("B   Covariance partition",loc="left")
    b.barh(y-.16,[x["between_pp"] for x in v],height=.28,color=blue,label="Between genera")
    b.barh(y+.16,[x["within_pp"] for x in v],height=.28,color=orange,label="Within genera")
    b.scatter([x["covariance_pp"] for x in v],y,marker="D",s=22,color="#333333",zorder=5,label="Total")
    b.set_yticks(y,[f"Radial × deep\n(n={v[0]['islands']})",f"Bilateral × deep\n(n={v[1]['islands']})",f"Tubular/bell × deep\n(n={v[2]['islands']})"])
    b.invert_yaxis();b.axvline(0,color=gray,lw=.7);b.set_xlim(-4.8,5.2)
    b.set_xlabel("Covariance difference (pp)")
    b.legend(loc="lower left",bbox_to_anchor=(.15,.015),bbox_transform=fig.transFigure,ncol=2,frameon=False)
    c.set_title("C   Radial–deep prevalence",loc="left")
    f=data["S9c"]["rows"][:2]; x=np.arange(2)
    d=[r["depth_pp"] for r in f];q=[r["conditional_symmetry_pp"] for r in f]
    c.bar(x,d,color=blue,width=.62,label="Depth prevalence")
    c.bar(x,q,bottom=d,color=orange,width=.62,label="Conditional symmetry")
    for i,row in enumerate(f):
        c.text(i,row["joint_pp"]+.25,f'{row["joint_pp"]:+.2f}',ha="center",va="bottom",fontsize=9)
    c.set_xticks(x,["North mid\n(n=264)","Tropical\n(n=201)"]);c.set_ylim(0,12.8)
    c.set_ylabel("Joint difference (pp)")
    c.legend(loc="lower right",bbox_to_anchor=(.965,.015),bbox_transform=fig.transFigure,ncol=1,frameon=False)
    save(fig,4,"Floral combinations and taxonomic composition")

    fig=plt.figure(figsize=(8.6,6.8))
    axes=np.array([[fig.add_axes([.20,.57,.29,.36]),fig.add_axes([.60,.57,.29,.36])],
                   [fig.add_axes([.20,.15,.29,.29]),fig.add_axes([.60,.15,.29,.29])]])
    allpan=data["S13d"]["strict_panels"]
    for ax,metric,title in [(axes[0,0],"brier","A   Profile-error gain"),(axes[0,1],"log_loss","B   Log-loss gain")]:
        mat=np.array([[next(z[metric] if z[metric] is not None else np.nan for z in allpan
                            if z["pair"]==list(pair) and z["region"]==reg) for reg in REGIONS] for pair in PAIRS])*1000
        lim=max(abs(mat[np.isfinite(mat)]).max(),1e-5)
        cmap=plt.get_cmap("RdBu").copy();cmap.set_bad("#e9e9e9")
        im=ax.imshow(np.ma.masked_invalid(mat),cmap=cmap,norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim),aspect="auto")
        ax.set_title(title,loc="left");ax.set_xticks(range(4),["N-mid","N-high","Trop","S-extra"],rotation=0)
        ax.set_yticks(range(6),[" × ".join(PAIR_LABELS[p] for p in pair) for pair in PAIRS])
        if metric=="log_loss":ax.tick_params(labelleft=False)
        for i in range(6):
            for j in range(4):
                val=mat[i,j]
                ax.text(j,i,"NE" if not np.isfinite(val) else f"{val:+.2f}",ha="center",va="center",
                        color="white" if np.isfinite(val) and abs(val)>.57*lim else "#202020",fontsize=8.1)
        ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,6,1),minor=True)
        ax.grid(which="minor",color="white",lw=1);ax.tick_params(which="minor",bottom=False,left=False)
        pos=ax.get_position()
        cax=fig.add_axes([pos.x1+.012,pos.y0,.012,pos.height])
        cb=fig.colorbar(im,cax=cax)
        cb.ax.set_title("×1,000",fontsize=8.0,pad=4)
    part=data["S13d"]["colour_symmetry_matched_fallback"]; x=np.arange(4)
    for ax,key,title in [(axes[1,0],"brier_components","C   Colour–symmetry: Brier"),
                         (axes[1,1],"log_loss_components","D   Colour–symmetry: log loss")]:
        common=np.array([z[key][0] for z in part])*1000
        extra=np.array([z[key][1] for z in part])*1000
        ax.bar(x,common,color=blue,width=.68,label="Common within-genus OR")
        ax.bar(x,extra,bottom=common,color=orange,width=.68,label="Genus-specific increment")
        ax.set_title(title,loc="left");ax.set_xticks(x,[f"{l}\n{z['islands']}" for l,z in zip(["N-mid","N-high","Trop","S-extra"],part)])
        ax.set_ylabel("Gain × 1,000");ax.set_ylim(0,max(common+extra)*1.23)
        ax.grid(axis="y",alpha=.15)
        for i,total in enumerate(common+extra):
            ax.text(i,total+max(common+extra)*.025,f"{total:.2f}",ha="center",va="bottom",fontsize=8.1)
    handles,labels=axes[1,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",bbox_to_anchor=(.5,.023),ncol=2,frameon=False)
    save(fig,5,"Joint floral profile prediction")


def renumber_pdf(raw, dst, former, new):
    """Only change the visible figure-number header, never empirical graphics."""
    import fitz
    with fitz.open(stream=raw,filetype="pdf") as doc:
        require(len(doc)==1,"one-page figure")
        p=doc[0]
        old="Figure "+former+" |"
        spans=[s for b in p.get_text("dict")["blocks"] if b["type"]==0 for l in b["lines"]
               for s in l["spans"] if s["text"].startswith(old)]
        require(len(spans)==1,"unique old title "+former)
        span=spans[0]
        title=span["text"].replace(old,"Figure "+new+" |",1)
        rect=fitz.Rect(span["bbox"])
        size=span["size"]
        # S9/S10 have a longer prefix. Fit replacement to the same title area.
        font="hebo" if "Bold" in span["font"] else "helv"
        size=min(size,rect.width/fitz.get_text_length(title,fontname=font,fontsize=1))
        before=p.get_pixmap(matrix=fitz.Matrix(1,1),alpha=False)
        p.add_redact_annot(rect,fill=(1,1,1))
        p.apply_redactions(images=0,graphics=0,text=0)
        rgb=((span["color"]>>16&255)/255,(span["color"]>>8&255)/255,(span["color"]&255)/255)
        # Align to the original baseline; the old title bounding box is the only redacted area.
        # Helvetica lacks the en dash in some PDF encodings; use an ASCII hyphen in the title only.
        p.insert_text((rect.x0,span["origin"][1]),title.replace("–","-").replace("−","-"),
                      fontsize=size,fontname=font,color=rgb)
        after=p.get_pixmap(matrix=fitz.Matrix(1,1),alpha=False)
        import numpy as np
        oldpix=np.frombuffer(before.samples,dtype=np.uint8).reshape(before.height,before.width,before.n)
        newpix=np.frombuffer(after.samples,dtype=np.uint8).reshape(after.height,after.width,after.n)
        diff=np.any(oldpix!=newpix,axis=2)
        # Tolerate anti-aliasing at the title-box edge only.
        x0,y0,x1,y1=max(0,math.floor(rect.x0)-3),max(0,math.floor(rect.y0)-3),min(diff.shape[1],math.ceil(rect.x1)+3),min(diff.shape[0],math.ceil(rect.y1)+3)
        diff[y0:y1,x0:x1]=False
        require(not diff.any(),"changed pixels outside figure-title area")
        require("Figure "+new+" |" in p.get_text() and old not in p.get_text(),"figure title renumber")
        doc.set_metadata({"author":"Anonymous","creator":"Figure renderer","title":dst.stem})
        doc.save(dst,garbage=4,deflate=True)


def captions_for(files):
    raw=files["BLINDED_WORKING/FIGURE_CAPTIONS_REVIEW.md"].decode()
    old={}
    for part in re.split(r"(?=^## (?:Supplementary )?Figure (?:[1-6]|S[1-8]) \|)",raw,flags=re.MULTILINE):
        m=re.match(r"^## (?:Supplementary )?Figure ([1-6]|S[1-8]) \|",part)
        if m:old[m[1]]=part.strip()
    require(set(old)==set("123456")|{"S3","S4","S8"},"parent legends")
    groups={}
    for new,former in [("1","1"),("2","4"),("3","5"),("6","6"),("S9","2"),("S10","3")]:
        label="Supplementary Figure "+new if new.startswith("S") else "Figure "+new
        groups[new]=re.sub(r"^## Figure "+former+r" \|","## "+label+" |",old[former],count=1)
    for k in ("S3","S4","S8"):groups[k]=old[k]
    groups["4"]="""## Figure 4 | Floral combinations and taxonomic composition
(a) All eight broad Direct reproductive-conditioning slots (Table S8b); open diamonds denote matched unadjusted slopes, filled circles adjusted slopes, solid lines pointwise 95% spatial-cluster intervals and dashed lines joint genus/geography sensitivity ranges (not confidence intervals). Each row uses its own matched island cohort; n is the island count. SC, self-compatibility; autonomy, autonomous/delayed selfing. (b) Between- and within-genus components of the tropical island–candidate-mainland covariance difference (Table S9b); diamonds show their sum, not the total joint-prevalence difference. (c) Climate-disjoint radial–deep joint-prevalence contrasts decomposed into depth and conditional symmetry terms (Table S9c; different cohorts from b). These post-hoc comparisons describe composition, not causal turnover or evolutionary change."""
    groups["5"]="""## Figure 5 | Joint floral profiles improve composition prediction
(a,b) All 24 strict Direct trait-pair by region slots (Table S13d); positive block-equal score gains favour joint over independent probabilities with identical predicted margins. NE, not estimable. (c,d) Colour–symmetry gains with matched unseen-genus fallback: independence to a common within-genus odds ratio, then to genus-specific joint profiles (Table S13b). Island counts are shown below regions. Positive increments are predictive gains; genus-equal Brier increments are negative in three regions. Composition skill does not establish recovery of the isolation gradient or a causal ecological mechanism."""
    return groups


def build(archive, renderer, out):
    parent_result=verify_parent(archive)
    _parent_manifest,files=read_archive(archive)
    main,si,plan=verify_text(files)
    data=source_data(files,si)
    out.mkdir(parents=True,exist_ok=True)
    bundle=out/"PRSB_PLANT_ASSEMBLY_AUTHOR_EDITING_ONLY"
    blind=bundle/"BLINDED_WORKING"; author=bundle/"AUTHOR_ONLY"; work=out/"working"
    for p in (blind,author,work):p.mkdir(parents=True,exist_ok=False)
    main_dir=blind/"MAIN_FIGURES";supp_dir=blind/"SUPPLEMENTARY_FIGURES";tables=blind/"AGGREGATE_RESULTS"
    for p in (main_dir,supp_dir,tables):p.mkdir()
    for n,b in files.items():
        if n.startswith("BLINDED_WORKING/AGGREGATE_RESULTS/") or n=="BLINDED_WORKING/Table_GBIF_download_citations.csv":
            (bundle/n).write_bytes(b)
        elif n.startswith("AUTHOR_ONLY/"):
            p=author/"PARENT_REVIEW_RECORDS"/Path(n).name
            p.parent.mkdir(exist_ok=True);p.write_bytes(b)
        elif n.startswith("BLINDED_WORKING/SUPPLEMENTARY_FIGURES/"):
            (bundle/n).write_bytes(b)
    def oldfigure(i):return files[f"BLINDED_WORKING/MAIN_FIGURES/Figure_{i}.pdf"]
    for new,former in [(1,1),(2,4),(6,6)]:
        (main_dir/f"Figure_{new}.pdf").write_bytes(oldfigure(former))
    renumber_pdf(oldfigure(5),main_dir/"Figure_3.pdf","5","3")
    renumber_pdf(oldfigure(2),supp_dir/"Figure_S9.pdf","2","S9")
    renumber_pdf(oldfigure(3),supp_dir/"Figure_S10.pdf","3","S10")
    make_figures(data,main_dir)
    groups=captions_for(files)
    captions="# Figure legends — Proceedings B author-editing copy\n\n"+"\n\n".join(groups[k] for k in ["1","2","3","4","5","6","S3","S4","S8","S9","S10"])+"\n"
    (blind/"FIGURE_CAPTIONS_REVIEW.md").write_text(captions,encoding="utf-8")
    (blind/"FIGURE_SOURCE_DATA.json").write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    for n,t in [(MAIN,main),(SI,si)]:(blind/n).write_text(t,encoding="utf-8")
    shutil.copy2(SOURCE/"EDIT_PLAN.json",author/"PLANT_ASSEMBLY_EDIT_PLAN.json")
    (author/"PARENT_VERIFICATION.json").write_text(json.dumps(parent_result,indent=2,allow_nan=False)+"\n")
    require(len(list(tables.glob("*.csv")))==22,"aggregate table count")
    require(all((bundle/n).read_bytes()==b for n,b in files.items() if n.startswith("BLINDED_WORKING/AGGREGATE_RESULTS/") or n=="BLINDED_WORKING/Table_GBIF_download_citations.csv"),"empirical CSV immutability")
    require(len(list(main_dir.glob("*.pdf")))==6 and len(list(supp_dir.glob("*.pdf")))==10,"figure roster")

    sys.path.insert(0,str(renderer/"scripts/submission"))
    import fitz
    from build_chapter1_geb_integrated_candidate import (
        BANNED,
        check_docx,
        convert_review_pdfs,
        raster_qa,
        save_blind_doc,
    )
    from present_chapter1_geb_comprehensive import restart_si_lists
    mdoc=blind/"Manuscript_PRSB_PLANT_ASSEMBLY_AUTHOR_EDITING.docx"
    sdoc=blind/"Supporting_Information_PRSB_PLANT_ASSEMBLY_AUTHOR_EDITING.docx"
    mains=[(str(i),main_dir/f"Figure_{i}.pdf") for i in range(1,7)]
    supp=[(f"S{i}",supp_dir/f"Figure_S{i}.pdf") for i in range(1,11)]
    save_blind_doc(blind/MAIN,mdoc,"PRSB manuscript",mains,work,groups)
    save_blind_doc(blind/SI,sdoc,"PRSB supporting information",supp,work,groups)
    restart_si_lists(sdoc)
    convert_review_pdfs(blind)
    pages={}
    for doc in (mdoc,sdoc):
        check_docx(doc,True)
        pages[doc.stem]=raster_qa(doc.with_suffix(".pdf"),out/"PAGE_QA"/doc.stem,True)
    for ident,p in mains+supp:
        with fitz.open(p) as pdf:
            require(len(pdf)==1 and not BANNED.search(pdf[0].get_text()),"figure preflight")
            require(not BANNED.search(json.dumps(pdf.metadata,ensure_ascii=False)),"figure metadata")
            if ident in ("4","5","3","S9","S10"):
                q=out/"PAGE_QA"/"figures";q.mkdir(exist_ok=True)
                pdf[0].get_pixmap(matrix=fitz.Matrix(1.65,1.65),alpha=False).save(q/f"Figure_{ident}.png")
    with fitz.open(mdoc.with_suffix(".pdf")) as pdf:
        text=" ".join(p.get_text() for p in pdf)
        for key in ("0.02463","0.02089","4.057","0.039","4.67","0.00663","0.09191","0.22031","Figure S10"):
            require(key in text,"missing rendered result: "+key)
    with fitz.open(sdoc.with_suffix(".pdf")) as pdf:
        text=" ".join(p.get_text() for p in pdf)
        require("S12.3" in text and "S15.3" in text and "Figure S10" in text,"supplement completeness")
    for p in blind.rglob("*"):
        if p.suffix in {".md",".csv",".json"}:require(not BANNED.search(p.read_text()),"anonymity: "+p.name)
    flags=[{"document":k,"page":p["page"],"flags":p["flags"]} for k,v in pages.items() for p in v if p["flags"]]
    audit={"abstract_words":185,"body_words":4709,"references":34,"original_aggregate_tables":22,"aggregate_rows":2291,
           "original_csvs_byte_identical":True,"gbif_dois":103,"S12_text_unchanged":True,"main_figures":6,
           "supplementary_figures":10,"new_aggregate_figures":2,"title_only_renumbered_figures":3,
           "figure4_partition_checks":True,"figure5_all_24_strict_panels":True,
           "figure_mapping":plan["figure_mapping"],"pages":{k:len(v) for k,v in pages.items()},"page_flags":flags,
           "parent_inner_sha256":plan["parent_inner_sha256"],"original_raw_inputs_replayed":False,"new_empirical_fit":False,
           "author_proof_complete":False,"ready_to_submit":False}
    (bundle/"README_DO_NOT_SUBMIT.txt").write_text("AI-assisted author-editing copy only. Frozen aggregate results, no raw-data refit or approval. Source-specific permissions, author proof and AI declaration, editor-approved access and submission authorization remain open.\n")
    (bundle/"REVIEW_MANIFEST.json").write_text(json.dumps({"audit":audit,"files":{str(p.relative_to(bundle)):
        {"bytes":p.stat().st_size,"sha256":sha(p.read_bytes())} for p in sorted(bundle.rglob("*")) if p.is_file()}},indent=2)+"\n")
    (out/"PAGE_QA"/"PAGE_AUDIT.json").write_text(json.dumps({"audit":audit,"pages":pages},indent=2)+"\n")
    target=out/"Chapter1_PRSB_PLANT_ASSEMBLY_AUTHOR_EDITING_ONLY.zip"
    with zipfile.ZipFile(target,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(bundle.rglob("*")):
            if p.is_file():z.write(p,p.relative_to(bundle.parent))
    print("PRSB_PLANT_ASSEMBLY_RESULT "+json.dumps(audit,allow_nan=False),flush=True)
    require(not flags,"automated page flags")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True);p.add_argument("--renderer",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();build(a.archive,a.renderer,a.out)
