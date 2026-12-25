from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
import fitz
P=Path(__file__).resolve().parent
O=P.parent/'REVIEWER_FILES'/'MAIN_FIGURES' if (P.parent/'REVIEWER_FILES').is_dir() else P.parent/'MAIN_FIGURES'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'pdf.fonttype':42})
ink='#253440'; blue='#416780'; teal='#19786e'; orange='#a76020'; grey='#6d777d'
def setup(w,h):
 f=plt.figure(figsize=(w/25.4,h/25.4)); a=f.add_axes([0,0,1,1]); a.set_xlim(0,w);a.set_ylim(h,0);a.axis('off');return f,a
def text(a,x,y,s,sz=8,b=False,ha='left',c=ink):
 a.text(x,y,s,ha=ha,va='center',fontsize=sz,fontweight='bold' if b else 'normal',color=c,linespacing=1.17)
def box(a,x,y,w,h,s,fc='white',ec=grey,sz=7.6,b=False):
 a.add_patch(Rectangle((x,y),w,h,facecolor=fc,edgecolor=ec,lw=.7))
 text(a,x+w/2,y+h/2,s,sz,b,'center')
def line(a,*pts,c=grey,arrow=True):
 for (x,y),(X,Y) in zip(pts[:-2],pts[1:-1]):a.plot([x,X],[y,Y],color=c,lw=.75,solid_capstyle='butt')
 (x,y),(X,Y)=pts[-2:];a.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>' if arrow else '-',mutation_scale=7,color=c,lw=.75,shrinkA=0,shrinkB=0))
def save(f,fn):
 dest=P if fn.startswith('Figure_S') and (P.parent/'REVIEWER_FILES').is_dir() else O
 f.savefig(dest/(fn+'.pdf'),metadata={'Author':'','Title':fn});f.savefig(dest/(fn+'.png'),dpi=450);plt.close(f)
def band(a,x,y,w,h,s,c):
 a.add_patch(Rectangle((x,y),w,h,facecolor='#f5f7f8',edgecolor='none'));text(a,x+1.5,y+2.8,s,8.2,True,c=c)
# Figure 1: geographic-first data dependency and hypothesis-specific inputs.
f,a=setup(175,157)
text(a,4,4,'(a) Recorded island floras',10,True)
text(a,91,4,'(b) Pollen-addition experiments',10,True)
text(a,44,39,'4,379 analytical floras',8,True,'center')
text(a,130,39,'2,969 records; 1,248 sites',8,True,'center')
for i,(label,col) in enumerate(zip(['N midlat.','N high lat.','Tropics','S extra.'],['#426c9e','#795b96','#15776e','#b16b24'])):
 text(a,5+20*i,43,'●',7,False,c=col);text(a,8+20*i,43,label,6.8)
text(a,94,43,'●',7,c=grey);text(a,97,43,'996 continental',7);text(a,132,43,'▲',7,c=orange);text(a,135,43,'252 positive distance',7)
text(a,4,49,'(c) From island records to the four hypotheses',10,True)
# All arrows below indicate actual data dependencies.
for x,head,body in [
 (4,'Island extraction','GSHHG ≥5 km²\n8,264 island units'),
 (63,'GBIF plant records','103 downloads\nPoint–polygon join'),
 (122,'Island × species roster','4,505 islands\n115,328 names')]:
 box(a,x,54,49,14,'','#f0f4f8',blue)
 text(a,x+24.5,57.8,head,8.0,True,'center',blue)
 text(a,x+24.5,63.5,body,7.5,False,'center')
line(a,(53,61),(63,61),c=blue);line(a,(112,61),(122,61),c=blue)
# Preserve the occurrence roster while its unique names define the trait targets.
line(a,(146.5,68),(146.5,72),(43,72),(43,76),c=blue)
line(a,(130.5,72),(130.5,76),c=blue)
box(a,4,76,78,11,'Retain island–species pairs\n1,039,757 records','#f0f4f8',blue,8.0,True)
box(a,90,76,81,11,'106,295 target angiosperms\nSpecies names screened for eligibility','#edf5f2',teal,8.0,True)
box(a,4,92,65,10,'Island covariates\nIsolation, area, climate','#f0f4f8',blue,7.8)
line(a,(76,87),(76,116),c=blue);line(a,(36.5,102),(36.5,116),c=blue)
box(a,90,91,81,10,'Trait tables; flora text → LLM / rules\nSpecies, trait value and source validation','#edf5f2',teal,7.8)
line(a,(130.5,87),(130.5,91),c=teal)
box(a,90,104,81,8,'Trait DB: 222,688 cells (Direct + Low)','#edf5f2',teal,8.0,True)
line(a,(130.5,101),(130.5,104),c=teal)
# Species traits are joined to the island roster for H1, H2 and H4.
line(a,(107,112),(107,116),c=teal)
box(a,4,116,121,10,'Join by accepted species name → island trait counts / scores\n4,379 floras (H1 union)','#eef4f3',teal,7.9,True)
# Independent inputs for H3 and H4; no arrow from island summary to H3.
box(a,132,116,39,10,'GloPL experiments\nSite-level isolation','#f0f4f8',blue,7.3)
line(a,(151.5,126),(151.5,141),c=blue)
# Direct scores for H3b bypass the island summary.
line(a,(171,108),(173.5,108),(173.5,148),(171,148),c=teal)
box(a,90,129,35,8,'Native bee richness','#f4f4f4',grey,7.2,True)
line(a,(107.5,137),(107.5,141),c=grey)
line(a,(82,126),(87,126),(87,139),(107.5,139),(107.5,141),c=teal)
line(a,(23.5,126),(23.5,141),c=teal);line(a,(65.5,126),(65.5,141),c=teal)
# H3 is spatially separate because its experimental units are different.
for x,w,head,body,c,fc in [
 (4,39,'H1 · Fig. 2','Reproductive assurance\n+ floral trait prevalences',teal,'#ecf5f2'),
 (46,39,'H2 · Figs. 3–4','Accessibility | assurance\nDepth × symmetry',orange,'#faf2e7'),
 (90,35,'H4 · Fig. 6','Open tubes ~ bee richness\n(at comparable isolation)',grey,'#f4f4f4'),
 (132,39,'H3 · Fig. 5','Pollen limitation: isolation\n+ Direct scores (H3b)',blue,'#f0f4f8')]:
 box(a,x,141,w,14,'',fc,c)
 text(a,x+w/2,144.5,head,8.2,True,'center',c)
 text(a,x+w/2,150.2,body,7.1,False,'center')
f.savefig(O/'skeleton.pdf');plt.close(f)
d=fitz.open(O/'skeleton.pdf');src=fitz.open(P/'archived_map_source.pdf');p=d[0];W,H=p.rect.width,p.rect.height
for i,clip in enumerate([fitz.Rect(37,53,316,192),fitz.Rect(37,211,316,352)]):
 p.show_pdf_page(fitz.Rect((4+87*i)/175*W,7/157*H,(84+87*i)/175*W,36/157*H),src,0,clip=clip,keep_proportion=True)
d.set_metadata({'title':'Global scope and data construction','author':''});d.save(O/'Figure_1.pdf',garbage=4,deflate=True);d.close();(O/'skeleton.pdf').unlink()
with fitz.open(O/'Figure_1.pdf') as d:d[0].get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(O/'Figure_1.png')
# Figure S9: actual historical construction plus measured evidence composition.
f,a=setup(175,185)
text(a,4,4,'(a) Species universe and quality-ordered acquisition',10,True)
box(a,4,9,167,10,'GBIF island flora: 115,328 names → angiosperm gate → 106,295 target species','#f0f4f8',blue,8.1,True)
box(a,4,24,53,19,'Pass 1 · High direct\nLiterature, floras, structured databases\nExact species / synonym', '#edf5f2',teal,7.3)
box(a,61,24,53,19,'Pass 2 · Medium direct\nUnresolved species-axis tasks\nSpecies-specific descriptions','#edf5f2',teal,7.3)
box(a,118,24,53,19,'Targeted source batches\nWFO, eFloras, Pladias, AusTraits,\nreproductive literature and datasets','#f0f4f8',blue,7.1)
for x in (30.5,87.5,144.5):line(a,(x,19),(x,24))
box(a,4,48,53,18,'Structured and rule-based extraction\nAccepted species + trait + value\nSource / original lineage','#f5f7f8',grey,7.1)
box(a,61,48,53,18,'LLM-assisted extraction\nFrozen species text + prompt / ontology\nJSONL claim + verbatim quotation','#f5f7f8',grey,7.0)
box(a,118,48,53,18,'Historical ChatGPT batches\nUnfrozen context; model-only\nnot direct without source evidence','#f7f4ee',grey,7.2)
line(a,(30.5,43),(30.5,48));line(a,(87.5,43),(87.5,48));line(a,(144.5,43),(144.5,46),(30.5,46),(30.5,48));line(a,(87.5,46),(87.5,48))
box(a,4,71,110,15,'Direct-evidence gate: taxon, trait definition, explicit source context and quotation\nDeduplicate original source lineages; resolve conflicts; High > Medium','#edf5f2',teal,7.5)
line(a,(30.5,66),(30.5,71));line(a,(87.5,66),(87.5,71))
box(a,118,71,53,15,'No admissible statement / conflict\nretain unknown; no family or global fill','#f7f4ee',grey,7.1)
line(a,(114,78.5),(118,78.5))
box(a,4,91,81,17,'Species / synonym direct ledger\n134,268 individual trait rows\n→ 102,932 species-axis cells','#edf5f2',teal,7.8,True)
box(a,90,91,81,17,'Pass 3 · genus × individual trait inference\nHistorical rule sets + validated consensus\nDominance and species / lineage holdout checks','#f7f4ee',grey,7.1)
line(a,(44.5,86),(44.5,91));line(a,(85,99.5),(90,99.5))
text(a,4,113,'(b) Frozen Database 1.0: measured composition by evidence tier',10,True)
# actual stacked horizontal bars; entire denominator, not inferred weights
colors=['#167a6c','#87bdb0','#d9a66b','#e3e5e7'];vals=[[22076,18645,41835,23739],[28751,23537,39347,14660],[5060,4863,38574,57798]];names=['Colour','Floral structure','Reproductive assurance']
text(a,171,116,'Resolved',6.5,True,'right')
for i,(name,vs) in enumerate(zip(names,vals)):
 y=119+i*10;text(a,4,y+3,name,7.6)
 left=42
 for c,v in zip(colors,vs):
  w=119*v/106295;a.add_patch(Rectangle((left,y),w,6,fc=c,ec='white',lw=.3));left+=w
 text(a,171,y+3,f'{sum(vs[:3]):,}',7.3,True,'right')
for i,(lab,c) in enumerate(zip(['High','Medium','Low','Unresolved'],colors)):
 x=42+i*30;a.add_patch(Rectangle((x,151),3,3,fc=c,ec='none'));text(a,x+4,152.5,lab,7.2)
text(a,4,158,'Final: 55,887 High + 47,045 Medium + 119,756 Low = 222,688 resolved cells',8,True)
text(a,4,163,'Low: 65,015 validated-lineage cells; 37,409 Wave33 probabilistic; 17,332 Wave34.',7.4)
text(a,4,169,'(c) Evidence flow into analyses',9,True)
for x,s,c in [(4,'H1: All / Direct\nIsland counts',teal),(46.5,'H2: All / Direct\nTrait scores',orange),(89,'H3b: Direct only\nH3a: GloPL sites',blue),(131.5,'H4: matched bees\nIsland tube counts',grey)]:
 box(a,x,173,39.5,10,s,'white',c,7.4)
save(f,'Figure_S9')
