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
# Figure 1: scope maps plus actual data construction and analytic joins.
f,a=setup(175,185)
text(a,4,4,'(a) Recorded island floras',10,True)
text(a,91,4,'(b) Pollen-addition experiments',10,True)
text(a,44,39,'4,379 floras; 8,264 geographic units',8,True,'center')
text(a,130,39,'2,969 records; 1,248 sites',8,True,'center')

for i,(label,col) in enumerate(zip(['N midlat.','N high lat.','Tropics','S extra.'],['#426c9e','#795b96','#15776e','#b16b24'])):
 text(a,5+20*i,43,'●',7,False,c=col);text(a,8+20*i,43,label,6.8) 
text(a,94,43,'●',7,c=grey);text(a,97,43,'996 continental',7);text(a,132,43,'▲',7,c=orange);text(a,135,43,'252 positive distance',7)
text(a,4,49,'(c) From sources to analysis-ready data',10,True)
band(a,4,53,100,7,'Trait database construction',teal)
band(a,109,53,62,7,'Spatial and external data',blue)
# trait lane with real distinctions
box(a,4,62,47,12,'Pass 1: High direct\nPapers, floras, trait datasets','#f5f7f8')
box(a,56,62,48,12,'Pass 2: Medium direct\nUnresolved: species web text','#f5f7f8')
box(a,4,79,47,15,'Source tables + text extraction\nTaxon / trait standardisation')
box(a,56,79,48,15,'Text / LLM candidate extraction\nSource and context checks\n(see Fig. S9)',sz=7.1)
line(a,(27.5,74),(27.5,79));line(a,(80,74),(80,79))
box(a,4,99,100,11,'Direct ledger: source-lineage deduplication, conflict resolution,\nevidence-tier assignment', '#ecf5f2',teal,7.7)
line(a,(27.5,94),(27.5,99));line(a,(80,94),(80,99))
box(a,4,115,48,12,'Direct High + Medium\n102,932 species-axis cells','#ecf5f2',teal,7.2)
box(a,56,115,48,12,'Pass 3: Low genus inference\n119,756 historical / validated cells','#f7f4ee',grey,7.2)
line(a,(28,110),(28,115));line(a,(80,110),(80,115))
box(a,4,132,100,12,'Database 1.0: 106,295 species × 3 axes; 222,688 resolved\n102,932 Direct + 119,756 Low; 96,197 unresolved','#ecf5f2',teal,8.0,True)
line(a,(28,127),(28,132));line(a,(80,127),(80,132))
box(a,109,62,62,12,'GBIF: 103 downloads\n1,039,757 island–species pairs','#f0f4f8',blue)
box(a,109,79,62,15,'GSHHG polygons + WorldClim PCs\nCorrected distance, area and climate','#f0f4f8',blue,7.3)
box(a,109,99,62,14,'Accepted name / island ID joins\n4,379-flora analytical union','#f0f4f8',blue,7.5,True)
line(a,(140,74),(140,76),(173,76),(173,105),(171,105));line(a,(140,94),(140,99))
box(a,109,118,30,13,'GloPL\n919 publications','#f0f4f8',blue)
box(a,142,118,29,13,'Native bees\n225 matched units','#f0f4f8',blue)
box(a,109,135,62,9,'Island × species × trait join','#ecf5f2',teal,7.8,True)
line(a,(104,138),(109,138));line(a,(140,113),(140,115),(140,134),(140,135))
# outputs with branch connectors, distinct joins indicated in labels
text(a,4,150,'(d) Analysis inputs and response variables',10,True)
xs=[4,46.5,89,131.5]; w=39.5
for x,title,body,c,fc in zip(xs,['H1 · Fig. 2','H2 · Figs. 3–4','H3 · Fig. 5','H4 · Fig. 6'],['Island × trait counts\n7 binary responses\nIsolation + covariates','Island × trait scores\nAccess | assurance\nDepth × symmetry','GloPL experiments\nH3a: distance\nH3b: Direct species scores','Bee × island join\nShallow/open prevalence\nRichness | distance, SC'],[teal,orange,blue,grey],['#ecf5f2','#faf2e7','#f0f4f8','#f4f4f4']):
 box(a,x,157,w,24,body,fc,c,7.2);text(a,x+w/2,160,title,8,True,'center',c)
 # move body down via text replacement
 a.texts[-2].set_position((x+w/2,170.8))
# Shared analytical matrix feeds H1/H2 and matches external experiments/bee data.
# Orthogonal routing; model-specific join keys are indicated in the boxes.
line(a,(140,144),(140,147),(24,147),arrow=False)
for x in [23.75,66.25,151.25]:
 line(a,(140 if x==151.25 else x,147),(x,147),(x,157))
# Keep heading outside the connectors.
for t in a.texts:
 if t.get_text().startswith('(d)'):t.set_position((4,153));t.set_text('(d) Analysis-specific joins')
# move model boxes down 2 mm to leave room? heading overlaps arrows, use label at far left above rail instead.
for t in a.texts:
 if t.get_text().startswith('(d)'):t.set_position((4,146));t.set_fontsize(8.2)
# rail starts at x24 and overlaps label; remove heading, label in caption.
for t in list(a.texts):
 if t.get_text().startswith('(d)'):t.remove()
# External sources connect by separate line around matrix. Explicitly show H3 and H4 source joins.
line(a,(124,131),(124,132),(106,132),(106,150),(108.75,150),(108.75,157),c=blue)
line(a,(93,144),(93,150),(108.75,150),c=teal,arrow=False)
line(a,(156.5,131),(156.5,133),(172,133),(172,150),(151.25,150),(151.25,157),c=grey)
f.savefig(O/'skeleton.pdf');plt.close(f)
d=fitz.open(O/'skeleton.pdf');src=fitz.open(P/'archived_map_source.pdf');p=d[0];W,H=p.rect.width,p.rect.height
for i,clip in enumerate([fitz.Rect(37,53,316,192),fitz.Rect(37,211,316,352)]):
 p.show_pdf_page(fitz.Rect((4+87*i)/175*W,7/185*H,(84+87*i)/175*W,36/185*H),src,0,clip=clip,keep_proportion=True)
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
