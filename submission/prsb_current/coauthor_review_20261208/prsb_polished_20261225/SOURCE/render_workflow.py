from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
import fitz
P=Path(__file__).resolve().parent; O=P.parent/'MAIN_FIGURES'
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
 f.savefig(O/(fn+'.pdf'),metadata={'Author':'','Title':fn});f.savefig(O/(fn+'.png'),dpi=450);plt.close(f)
def band(a,x,y,w,h,s,c):
 a.add_patch(Rectangle((x,y),w,h,facecolor='#f5f7f8',edgecolor='none'));text(a,x+1.5,y+2.8,s,8.2,True,c=c)
# Figure 1: geographic extraction, taxon map, explicit relational join, model inputs.
f,a=setup(175,190)
text(a,4,4,'(a) Recorded island floras',10,True)
text(a,91,4,'(b) Pollen-addition experiments',10,True)
text(a,44,39,'4,379 analytical floras',8,True,'center')
text(a,130,39,'2,969 records; 1,248 sites',8,True,'center')
for i,(label,col) in enumerate(zip(['N midlat.','N high lat.','Tropics','S extra.'],['#426c9e','#795b96','#15776e','#b16b24'])):
 text(a,5+20*i,43,'●',7,False,c=col);text(a,8+20*i,43,label,6.8)
text(a,94,43,'●',7,c=grey);text(a,97,43,'996 continental',7);text(a,132,43,'▲',7,c=orange);text(a,135,43,'252 positive distance',7)
text(a,4,49,'(c) Two data streams linked by accepted species name',10,True)
band(a,4,53,81,6,'Island occurrence data',blue)
band(a,90,53,81,6,'Species-level trait database',teal)
box(a,4,61,81,12,'GSHHG 2.3.7 high-resolution L1 land polygons\n≥5 km²; continental land excluded; 8,264 units','#f0f4f8',blue,7.6)
box(a,4,77,81,12,'GBIF vascular-plant occurrences (103 blocks)\n2 km query buffer; coordinates; no year restriction','#f0f4f8',blue,7.5)
box(a,4,93,81,14,'Exact point-in-original-polygon assignment\nGlobal GBIF-ID deduplication; accepted species names\n1,039,757 pairs; 4,505 roster islands','#f0f4f8',blue,7.4)
line(a,(44.5,73),(44.5,77));line(a,(44.5,89),(44.5,93))
box(a,90,61,81,12,'Names from GBIF flora: 115,328 vascular plants\nAngiosperm gate → 106,295 target species','#edf5f2',teal,7.7,True)
box(a,90,77,81,12,'Published trait tables + flora / literature text\nLLM / rule extraction: e.g. self-compatible → SC','#edf5f2',teal,7.4)
box(a,90,93,81,14,'Quality-ordered direct evidence and genus inference\nTaxonomy, controlled vocabulary, source provenance\n222,688 resolved / 318,885 species-axis cells','#edf5f2',teal,7.4)
line(a,(130.5,73),(130.5,77));line(a,(130.5,89),(130.5,93))
# two small relational tables, schema only
def tbl(x,y,w,labels,rows,c):
 h=4.4;cw=w/len(labels)
 for j,row in enumerate([labels]+rows):
  for i,val in enumerate(row):
   xx=x+i*cw;yy=y+j*h;a.add_patch(Rectangle((xx,yy),cw,h,fc='#e7eff4' if j==0 else 'white',ec='#9ba8ad',lw=.45))
   text(a,xx+cw/2,yy+h/2,val,6.9,j==0,'center',c if j==0 else ink)
tbl(4,111,81,['island_id','accepted_species'],[['Island i','Species A'],['Island i','Species B'],['Island j','Species A']],blue)
tbl(90,111,81,['accepted_species','trait','state'],[['Species A','SC / SI','SC'],['Species B','SC / SI','SI'],['Species C','SC / SI','unresolved']],teal)
line(a,(44.5,107),(44.5,111));line(a,(130.5,107),(130.5,111))
text(a,87.5,131,'Join key: accepted_species',8.4,True,'center')
line(a,(64.75,129),(64.75,133),(87.5,133),arrow=False);line(a,(103.5,129),(103.5,133),(87.5,133),arrow=False)
box(a,4,136,109,15,'Island × species × individual trait → group by island_id\nOne species per island; only classifiable trait states count\n4,379-flora union after trait and model-covariate eligibility','#eef4f3',teal,7.6,True)
line(a,(87.5,133),(87.5,136))
box(a,118,136,53,15,'Island covariates (island_id)\nCoastline distance, area, climate PCs\n4 regions; spatial blocks','#f0f4f8',blue,7.3)
line(a,(118,143.5),(113,143.5),c=blue)
# real aggregate example, before covariate filters
text(a,4,155,'Worked example: one roster island, self-compatibility (SC)',8.4,True)
text(a,4,160,'42 recorded species',7.4)
left=42
for v,c in [(18,teal),(4,orange),(20,'#dce0e2')]:
 w=76*v/42;a.add_patch(Rectangle((left,157),w,6,fc=c,ec='white',lw=.5));text(a,left+w/2,160,str(v),7,True,'center','white' if c!= '#dce0e2' else ink);left+=w
text(a,121,160,'SC fraction = 18/22 = 81.8%',7.9,True)
for x,c,l in [(42,teal,'SC'),(62,orange,'SI'),(82,'#dce0e2','Not classifiable')]:
 a.add_patch(Rectangle((x,164),2.6,2.6,fc=c,ec='none'));text(a,x+3.7,165.3,l,6.8)
text(a,4,171,'(d) Analysis datasets and response variables',9,True)
for x,title,body,c,fc in zip([4,46.5,89,131.5],['H1 · Fig. 2','H2 · Figs. 3–4','H3 · Fig. 5','H4 · Fig. 6'],['Island trait counts\nSeven binary traits','Island trait scores\nAccess | assurance','GloPL sites / species\nDistance / Direct scores','Native bee × island\nOpen-tube prevalence'],[teal,orange,blue,grey],['#ecf5f2','#faf2e7','#f0f4f8','#f4f4f4']):
 box(a,x,175,39.5,12,body,fc,c,7.1);text(a,x+19.75,177.5,title,7.9,True,'center',c);a.texts[-2].set_position((x+19.75,183))
f.savefig(O/'skeleton.pdf');plt.close(f)
d=fitz.open(O/'skeleton.pdf');src=fitz.open(P/'archived_map_source.pdf');p=d[0];W,H=p.rect.width,p.rect.height
for i,clip in enumerate([fitz.Rect(37,53,316,192),fitz.Rect(37,211,316,352)]):
 p.show_pdf_page(fitz.Rect((4+87*i)/175*W,7/190*H,(84+87*i)/175*W,36/190*H),src,0,clip=clip,keep_proportion=True)
d.set_metadata({'title':'Global scope and data construction','author':''});d.save(O/'Figure_1.pdf',garbage=4,deflate=True);d.close();(O/'skeleton.pdf').unlink()
with fitz.open(O/'Figure_1.pdf') as d:d[0].get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(O/'Figure_1.png')
# Figure S9: actual historical construction plus measured evidence composition.
f,a=setup(175,185)
text(a,4,4,'(a) Species universe and quality-ordered acquisition',10,True)
box(a,4,9,167,10,'115,328 accepted vascular-plant names → angiosperm gate → 106,295 eligible species','#f0f4f8',blue,8.1,True)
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
